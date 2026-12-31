//! pq_nif: the numerical kernels of the Photonic QC Framework (FS section 8).
#![allow(clippy::type_complexity)] // the arguments of the NIFs are nested lists and tuples; the lint also fires in the code that rustler generates
use rustler::{Atom, Binary, Encoder, Env, NifResult, ResourceArc, Term};
use std::collections::HashMap;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::sync::atomic::{AtomicBool, Ordering};

pub mod ad;
pub mod boson;
pub mod eehard;
pub mod sabs;
pub mod prompt;
pub mod fock;
pub mod fockdmb;
pub mod ffslp;
pub mod fockgrad;
pub mod fockplan;
pub mod fockstate;
pub mod gaussian;
pub mod gbs;
pub mod gpu;
pub mod grass;
pub mod hcount;
pub mod hafnian;
pub mod mesh;
pub mod mfactor;
pub mod mgcd;
pub mod mpreal;
mod ncpair;
mod zgamma;
pub mod num;
pub mod perm;
pub mod polymul;
pub mod rpoly;
pub mod rng;
mod dycc;
mod fsr;
mod gq;
mod gt;
mod decays;
mod wpp;
mod evolve;
mod shift;
mod zpol;
mod pairs;
mod zpp;
mod nudis;
mod topline;
pub mod toronto;

use num::C64;

mod atoms {
    rustler::atoms! {
        ok, error, dimension_limit, count, max, cmat, bad_shape, non_finite, cancelled, nif_panic,
        cancel, threads, scale, positions, blocks, input, output, permanent_scale,
        algorithm, seed, stream_start, max_enumeration, clifford_clifford, brute_force, imat, shots, patterns,
        probability_sum, photon_number_overflow, cvec, subsets, terms, non_physical_state, not_positive_definite,
        size, rvec, rmat, not_symplectic, homodyne, pnr, threshold, unsupported_input, pq_bug, beamsplitter,
        max_photons, max_per_mode, max_clicks, truncated_mass, negative_probability, nonzero_mean_threshold,
        phaseshift, kerr, passive, displacement, squeezing, loss, fix_outcome, stream, singular_matrix, stream_ref, metropolis, burn_in, thin, chains, acceptance_rate,
        probability, photons, shared, thermal_loss, extra, device, cpu, gpu, auto, reason,
        overflow, packing, q, add, mul, pow, rat, complex, expi, sym, exp, bad_prime, sub, singular, bad, failed, domain, no_convergence, bad_program, ad, const_ = "const"
    }
}

/// NIF version {Major, Minor, Patch}; checked by pq_nif.erl at load time and in the node handshake.
const VERSION: (u32, u32, u32) = (0, 2, 0);
/// The largest rng_u64 count served on a normal scheduler (FS 8.1: only a small rng_u64 may run there).
const RNG_MAX_COUNT: usize = 65_536;

pub struct CancelToken(AtomicBool);

/// One shot's stream (FS 9.3), held between calls when a shot is driven step by step from Erlang.
pub struct StreamRes(std::sync::Mutex<rng::Stream>);

#[rustler::resource_impl]
impl rustler::Resource for StreamRes {}

/// stream_new(Seed, Stream): the stream (Seed, Stream) as a resource; kernels given it as stream_ref draw from it in
/// order
#[rustler::nif]
fn stream_new(seed: u64, stream: u64) -> ResourceArc<StreamRes> {
    ResourceArc::new(StreamRes(std::sync::Mutex::new(rng::Stream::new(seed, stream))))
}

fn stream_ref(opts: Term) -> NifResult<Option<ResourceArc<StreamRes>>> {
    match opts.map_get(atoms::stream_ref()) {
        Ok(t) => Ok(Some(t.decode()?)),
        Err(_) => Ok(None),
    }
}

#[rustler::resource_impl]
impl rustler::Resource for CancelToken {}

#[rustler::nif]
fn nif_version() -> (u32, u32, u32, String) {
    (VERSION.0, VERSION.1, VERSION.2, env!("PQ_TARGET").to_string())
}

#[rustler::nif]
fn cancel_token_new() -> ResourceArc<CancelToken> {
    ResourceArc::new(CancelToken(AtomicBool::new(false)))
}

#[rustler::nif]
fn cancel_token_set(token: ResourceArc<CancelToken>) -> Atom {
    token.0.store(true, Ordering::Relaxed);
    atoms::ok()
}

#[rustler::nif]
fn rng_u64<'a>(env: Env<'a>, seed: u64, stream: u64, count: usize) -> NifResult<Term<'a>> {
    if count > RNG_MAX_COUNT {
        let detail = rustler::Term::map_from_pairs(
            env,
            &[(atoms::count().encode(env), count.encode(env)), (atoms::max().encode(env), RNG_MAX_COUNT.encode(env))],
        )?;
        return Ok((atoms::error(), (atoms::dimension_limit(), detail)).encode(env));
    }
    Ok((atoms::ok(), rng::u64s(seed, stream, count)).encode(env))
}

/// A packed complex matrix {cmat, Rows, Cols, Binary} (FS 8.2); a wrong size is bad_shape.
fn cmat(term: Term) -> Result<(Vec<C64>, usize, usize), String> {
    let (tag, rows, cols, bin): (Atom, usize, usize, Binary) = term.decode().map_err(|_| "not a cmat".to_string())?;
    if tag != atoms::cmat() || rows == 0 || cols == 0 {
        return Err("not a cmat".into());
    }
    if bin.len() != 16 * rows * cols {
        return Err(format!("cmat {rows}x{cols} needs {} bytes, got {}", 16 * rows * cols, bin.len()));
    }
    let f = |k: usize| f64::from_le_bytes(bin[8 * k..8 * k + 8].try_into().unwrap());
    Ok(((0..rows * cols).map(|e| C64::new(f(2 * e), f(2 * e + 1))).collect(), rows, cols))
}

struct KernelOpts {
    cancel: Option<ResourceArc<CancelToken>>,
    threads: usize,
    device: Device,
}

/// Where a permanent runs (Phase 4, FS 15 item 5): device => cpu (default) | gpu | auto (the GPU from n = GPU_AUTO_N
/// when one is available)
#[derive(Clone, Copy, PartialEq)]
enum Device {
    Cpu,
    Gpu,
    Auto,
}

/// Spike G1 on the GB10: the GPU passes 20 CPU threads from n = 24
const GPU_AUTO_N: usize = 24;

fn kernel_opts(opts: Term) -> NifResult<KernelOpts> {
    let cancel = match opts.map_get(atoms::cancel()) {
        Ok(t) => Some(t.decode::<ResourceArc<CancelToken>>()?),
        Err(_) => None,
    };
    let threads = match opts.map_get(atoms::threads()) {
        Ok(t) => t.decode::<usize>()?.max(1),
        Err(_) => 1,
    };
    let device = match opts.map_get(atoms::device()) {
        Ok(t) => {
            let a: Atom = t.decode()?;
            if a == atoms::gpu() { Device::Gpu } else if a == atoms::auto() { Device::Auto } else if a == atoms::cpu() { Device::Cpu } else { return Err(rustler::Error::BadArg) }
        }
        Err(_) => Device::Cpu,
    };
    Ok(KernelOpts { cancel, threads, device })
}

fn error<'a, T: Encoder>(env: Env<'a>, detail: T) -> Term<'a> {
    (atoms::error(), detail).encode(env)
}

fn bad_shape<'a>(env: Env<'a>, msg: &str) -> Term<'a> {
    error(env, (atoms::bad_shape(), msg.to_string()))
}

fn perm_error<'a>(env: Env<'a>, e: perm::Error) -> Term<'a> {
    match e {
        perm::Error::BadShape(m) => bad_shape(env, m),
        perm::Error::TooLarge(_) => {
            let detail = Term::map_from_pairs(env, &[(atoms::positions().encode(env), perm::MAX_POSITIONS.encode(env))])
                .unwrap();
            error(env, (atoms::dimension_limit(), detail))
        }
        perm::Error::Cancelled => error(env, atoms::cancelled()),
        perm::Error::NonFinite(w) => error(env, (atoms::non_finite(), if w == "input" { atoms::input() } else { atoms::output() })),
    }
}

fn info<'a>(env: Env<'a>, r: &perm::PermResult, scale_key: Atom) -> Term<'a> {
    Term::map_from_pairs(
        env,
        &[
            (scale_key.encode(env), r.scale.encode(env)),
            (atoms::positions().encode(env), r.positions.encode(env)),
            (atoms::blocks().encode(env), r.blocks.encode(env)),
        ],
    )
    .unwrap()
}

/// Runs a kernel with panics caught at the boundary (FS 8.1: {error, {nif_panic, Message}}).
fn guarded<'a>(env: Env<'a>, f: impl FnOnce() -> Term<'a>) -> Term<'a> {
    match catch_unwind(AssertUnwindSafe(f)) {
        Ok(t) => t,
        Err(p) => {
            let msg = p
                .downcast_ref::<&str>()
                .map(|s| s.to_string())
                .or_else(|| p.downcast_ref::<String>().cloned())
                .unwrap_or_else(|| "panic".into());
            error(env, (atoms::nif_panic(), msg))
        }
    }
}

fn cancelled_fn(o: &KernelOpts) -> impl Fn() -> bool + Sync + '_ {
    move || o.cancel.as_ref().is_some_and(|t| t.0.load(Ordering::Relaxed))
}

#[rustler::nif(schedule = "DirtyCpu")]
fn permanent<'a>(env: Env<'a>, m: Term<'a>, opts: Term<'a>) -> NifResult<Term<'a>> {
    let o = kernel_opts(opts)?;
    let (a, rows, cols) = match cmat(m) {
        Ok(x) => x,
        Err(e) => return Ok(bad_shape(env, &e)),
    };
    if rows != cols {
        return Ok(bad_shape(env, "permanent needs a square matrix"));
    }
    let cancel = cancelled_fn(&o);
    Ok(guarded(env, || match permanent_on(&a, rows, &o, &cancel) {
        Ok((r, dev)) => (atoms::ok(), ((r.value.re, r.value.im), info_on(env, &r, atoms::scale(), dev))).encode(env),
        Err(t) => t(env),
    }))
}

type ErrFn = Box<dyn for<'b> FnOnce(Env<'b>) -> Term<'b>>;

/// perm of a square matrix on the device the options ask for: the GPU kernel for device => gpu (an error when there
/// is none), or for auto from GPU_AUTO_N when there is one; else the CPU kernel
fn permanent_on(a: &[C64], n: usize, o: &KernelOpts, cancel: &(dyn Fn() -> bool + Sync)) -> Result<(perm::PermResult, Atom), ErrFn> {
    let use_gpu = match o.device {
        Device::Cpu => false,
        Device::Gpu => true,
        Device::Auto => n >= GPU_AUTO_N && gpu::device().is_ok(),
    };
    if use_gpu {
        return match gpu::permanent_cancellable(a, n, cancel) {
            Ok(r) => Ok((r, atoms::gpu())),
            Err(gpu::Error::Unavailable(why)) => Err(Box::new(move |env| {
                let d = Term::map_from_pairs(env, &[(atoms::device().encode(env), atoms::gpu().encode(env)),
                                                    (atoms::reason().encode(env), why.encode(env))]).unwrap();
                error(env, (atoms::unsupported_input(), d))
            })),
            Err(gpu::Error::Cancelled) => Err(Box::new(|env| error(env, atoms::cancelled()))),
            Err(gpu::Error::NonFinite) => Err(Box::new(|env| perm_error(env, perm::Error::NonFinite("output")))),
            Err(gpu::Error::BadShape(m)) => Err(Box::new(move |env| bad_shape(env, m))),
        };
    }
    match perm::permanent(a, n, o.threads, cancel) {
        Ok(r) => Ok((r, atoms::cpu())),
        Err(e) => Err(Box::new(move |env| perm_error(env, e))),
    }
}

/// the submatrix with rows and columns repeated by their multiplicities, when every multiplicity is 0 or 1 (the
/// GPU kernel's case); None otherwise
fn plain_submatrix(a: &[C64], rows: usize, cols: usize, r: &[u32], c: &[u32]) -> Option<(Vec<C64>, usize)> {
    if r.len() != rows || c.len() != cols || r.iter().chain(c).any(|&x| x > 1) {
        return None;
    }
    let ri: Vec<usize> = (0..rows).filter(|&i| r[i] == 1).collect();
    let ci: Vec<usize> = (0..cols).filter(|&j| c[j] == 1).collect();
    if ri.len() != ci.len() {
        return None;
    }
    Some((ri.iter().flat_map(|&i| ci.iter().map(move |&j| a[i * cols + j])).collect(), ri.len()))
}

fn info_on<'a>(env: Env<'a>, r: &perm::PermResult, scale_key: Atom, dev: Atom) -> Term<'a> {
    info(env, r, scale_key).map_put(atoms::device().encode(env), dev.encode(env)).unwrap()
}

#[rustler::nif(schedule = "DirtyCpu")]
fn permanent_repeated<'a>(
    env: Env<'a>,
    m: Term<'a>,
    row_mult: Vec<u32>,
    col_mult: Vec<u32>,
    opts: Term<'a>,
) -> NifResult<Term<'a>> {
    let o = kernel_opts(opts)?;
    let (a, rows, cols) = match cmat(m) {
        Ok(x) => x,
        Err(e) => return Ok(bad_shape(env, &e)),
    };
    let cancel = cancelled_fn(&o);
    // the GPU kernel covers multiplicities 0 and 1; repeated rows or columns stay on the CPU
    if o.device != Device::Cpu {
        if let Some((sub, n)) = plain_submatrix(&a, rows, cols, &row_mult, &col_mult) {
            return Ok(guarded(env, || match permanent_on(&sub, n, &o, &cancel) {
                Ok((r, dev)) => (atoms::ok(), ((r.value.re, r.value.im), info_on(env, &r, atoms::scale(), dev))).encode(env),
                Err(t) => t(env),
            }));
        }
    }
    Ok(guarded(env, || match perm::permanent_repeated(&a, rows, cols, &row_mult, &col_mult, o.threads, &cancel) {
        Ok(r) => (atoms::ok(), ((r.value.re, r.value.im), info_on(env, &r, atoms::scale(), atoms::cpu()))).encode(env),
        Err(e) => perm_error(env, e),
    }))
}

#[rustler::nif(schedule = "DirtyCpu")]
fn bs_probability<'a>(
    env: Env<'a>,
    u: Term<'a>,
    input: Vec<u32>,
    output: Vec<u32>,
    opts: Term<'a>,
) -> NifResult<Term<'a>> {
    let o = kernel_opts(opts)?;
    let (a, rows, cols) = match cmat(u) {
        Ok(x) => x,
        Err(e) => return Ok(bad_shape(env, &e)),
    };
    if rows != cols {
        return Ok(bad_shape(env, "bs_probability needs a square unitary"));
    }
    let cancel = cancelled_fn(&o);
    // collision-free patterns on the GPU: |perm(U_(T,S))|^2, every factorial 1
    if o.device != Device::Cpu && input.iter().sum::<u32>() == output.iter().sum::<u32>() {
        if let Some((sub, n)) = plain_submatrix(&a, rows, cols, &output, &input) {
            return Ok(guarded(env, || match permanent_on(&sub, n, &o, &cancel) {
                Ok((r, dev)) => {
                    let p = r.value.re * r.value.re + r.value.im * r.value.im;
                    (atoms::ok(), (p, info_on(env, &r, atoms::permanent_scale(), dev))).encode(env)
                }
                Err(t) => t(env),
            }));
        }
    }
    Ok(guarded(env, || match perm::bs_probability(&a, rows, &input, &output, o.threads, &cancel) {
        Ok((p, r)) => (atoms::ok(), (p, info_on(env, &r, atoms::permanent_scale(), atoms::cpu()))).encode(env),
        Err(e) => perm_error(env, e),
    }))
}

fn opt<'a, T: rustler::Decoder<'a>>(opts: Term<'a>, key: Atom, default: T) -> NifResult<T> {
    match opts.map_get(key) {
        Ok(t) => t.decode(),
        Err(_) => Ok(default),
    }
}

/// sample_boson(U, InputOcc, NShots, Opts) (FS 8.4): shot i uses stream (seed, stream_start + i).
/// Opts: algorithm (clifford_clifford | brute_force), seed, stream_start, max_enumeration, cancel.
#[rustler::nif(schedule = "DirtyCpu")]
fn sample_boson_raw<'a>(env: Env<'a>, u: Term<'a>, input: Vec<u32>, shots: usize, opts: Term<'a>) -> NifResult<Term<'a>> {
    let o = kernel_opts(opts)?;
    let (a, rows, cols) = match cmat(u) {
        Ok(x) => x,
        Err(e) => return Ok(bad_shape(env, &e)),
    };
    if rows != cols || input.len() != rows {
        return Ok(bad_shape(env, "sample_boson needs a square unitary and one occupation per mode"));
    }
    let n: u64 = input.iter().map(|&x| x as u64).sum();
    if n > 65535 {
        return Ok(error(env, (atoms::photon_number_overflow(), n)));
    }
    let alg_atom: Atom = opt(opts, atoms::algorithm(), atoms::clifford_clifford())?;
    let seed: u64 = opt(opts, atoms::seed(), 0u64)?;
    let start: u64 = opt(opts, atoms::stream_start(), 0u64)?;
    let max_enum: u64 = opt(opts, atoms::max_enumeration(), 1_000_000u64)?;
    let algorithm = if alg_atom == atoms::brute_force() {
        boson::Algorithm::BruteForce { max_enumeration: max_enum }
    } else if alg_atom == atoms::clifford_clifford() {
        boson::Algorithm::CliffordClifford
    } else if alg_atom == atoms::metropolis() {
        boson::Algorithm::Metropolis {
            burn_in: opt(opts, atoms::burn_in(), 100usize)?,
            thin: opt(opts, atoms::thin(), 10usize)?,
            chains: opt(opts, atoms::chains(), shots.clamp(1, 8))?,
        }
    } else {
        return Err(rustler::Error::BadArg);
    };
    // loss => {input | output, [Eta]} (FR-B05)
    let loss = match opts.map_get(atoms::loss()) {
        Ok(t) => {
            let (place, etas): (Atom, Vec<f64>) = t.decode()?;
            if place == atoms::input() { boson::Loss::Input(etas) } else if place == atoms::output() { boson::Loss::Output(etas) } else { return Err(rustler::Error::BadArg) }
        }
        Err(_) => boson::Loss::None,
    };
    // shared => [P] (Phase 4): per input mode the probability of the shared internal state
    let shared: Option<Vec<f64>> = match opts.map_get(atoms::shared()) {
        Ok(t) => Some(t.decode()?),
        Err(_) => None,
    };
    // extra => [Q] (Phase 4): per input mode the probability of one more, distinguishable photon
    let extra: Option<Vec<f64>> = match opts.map_get(atoms::extra()) {
        Ok(t) => Some(t.decode()?),
        Err(_) => None,
    };
    let cancel = cancelled_fn(&o);
    let result = match (algorithm, &loss, &shared, &extra) {
        (boson::Algorithm::Metropolis { burn_in, thin, chains }, boson::Loss::None, None, None) => {
            boson::metropolis(&a, rows, &input, shots, seed, burn_in, thin, chains, &cancel).map(|(s, r)| (s, Some(r)))
        }
        (alg, _, _, _) => boson::sample_boson_noisy(&a, rows, &input, shots, seed, start, alg, &loss, shared.as_deref(),
                                                    extra.as_deref(), &cancel)
            .map(|s| (s, None)),
    };
    Ok(guarded(env, || match result {
        Ok((samples, rate)) => {
            let mut bin = rustler::OwnedBinary::new(samples.len() * 2).expect("binary");
            for (k, x) in samples.iter().enumerate() {
                bin.as_mut_slice()[2 * k..2 * k + 2].copy_from_slice(&(*x as u16).to_le_bytes());
            }
            let packed = (atoms::imat(), shots, rows, bin.release(env));
            let mut pairs = vec![(atoms::algorithm().encode(env), alg_atom.encode(env)), (atoms::shots().encode(env), shots.encode(env))];
            if let Some(r) = rate {
                pairs.push((atoms::acceptance_rate().encode(env), r.encode(env)));
            }
            let info = Term::map_from_pairs(env, &pairs).unwrap();
            (atoms::ok(), (packed, info)).encode(env)
        }
        Err(boson::Error::BadShape(m)) => bad_shape(env, m),
        Err(boson::Error::TooManyPatterns(p)) => {
            let detail = Term::map_from_pairs(
                env,
                &[(atoms::patterns().encode(env), p.encode(env)), (atoms::max().encode(env), max_enum.encode(env))],
            )
            .unwrap();
            error(env, (atoms::dimension_limit(), detail))
        }
        Err(boson::Error::ProbabilitySum(t)) => error(env, (atoms::probability_sum(), t)),
        Err(boson::Error::Cancelled) => error(env, atoms::cancelled()),
    }))
}

/// A packed complex vector {cvec, Len, Binary}.
fn cvec(term: Term) -> Result<Vec<C64>, String> {
    let (tag, len, bin): (Atom, usize, Binary) = term.decode().map_err(|_| "not a cvec".to_string())?;
    if tag != atoms::cvec() || bin.len() != 16 * len {
        return Err("not a cvec of its length".into());
    }
    let f = |k: usize| f64::from_le_bytes(bin[8 * k..8 * k + 8].try_into().unwrap());
    Ok((0..len).map(|e| C64::new(f(2 * e), f(2 * e + 1))).collect())
}

fn haf_result<'a>(env: Env<'a>, r: Result<hafnian::HafResult, hafnian::Error>) -> Term<'a> {
    match r {
        Ok(h) => {
            let info = Term::map_from_pairs(
                env,
                &[(atoms::scale().encode(env), h.scale.encode(env)), (atoms::subsets().encode(env), h.subsets.encode(env))],
            )
            .unwrap();
            (atoms::ok(), ((h.value.re, h.value.im), info)).encode(env)
        }
        Err(hafnian::Error::BadShape(m)) => bad_shape(env, m),
        Err(hafnian::Error::TooLarge(m)) => {
            let d = Term::map_from_pairs(env, &[(atoms::size().encode(env), m.encode(env))]).unwrap();
            error(env, (atoms::dimension_limit(), d))
        }
        Err(hafnian::Error::Cancelled) => error(env, atoms::cancelled()),
        Err(hafnian::Error::NonFinite(w)) => {
            error(env, (atoms::non_finite(), if w == "input" { atoms::input() } else { atoms::output() }))
        }
    }
}

fn square(term: Term) -> Result<(Vec<C64>, usize), String> {
    let (a, r, c) = cmat(term)?;
    if r != c {
        return Err("a square matrix is needed".into());
    }
    Ok((a, r))
}

#[rustler::nif(schedule = "DirtyCpu")]
fn hafnian<'a>(env: Env<'a>, m: Term<'a>, opts: Term<'a>) -> NifResult<Term<'a>> {
    let o = kernel_opts(opts)?;
    let (a, n) = match square(m) {
        Ok(x) => x,
        Err(e) => return Ok(bad_shape(env, &e)),
    };
    let cancel = cancelled_fn(&o);
    let ones = vec![1u32; n];
    Ok(guarded(env, || haf_on(env, &a, n, None, &ones, &o, &cancel)))
}

/// the (loop) hafnian with repeated indices on the device the options ask for: device => gpu runs the expanded
/// matrix on the GPU unless Kan's formula is cheaper (then the CPU); auto keeps the CPU (spike G1: the GB10's FP64
/// rate does not beat 20 CPU threads up to m = 40)
fn haf_on<'a>(env: Env<'a>, a: &[C64], n: usize, loops: Option<&[C64]>, mult: &[u32], o: &KernelOpts,
              cancel: &(dyn Fn() -> bool + Sync)) -> Term<'a> {
    let on_cpu = |r: Result<hafnian::HafResult, hafnian::Error>| put_haf(env, r, atoms::cpu());
    if o.device != Device::Gpu || mult.len() != n || a.len() != n * n || hafnian::kan_is_cheaper(n, mult) {
        return on_cpu(hafnian::hafnian_repeated(a, n, loops, mult, o.threads, cancel));
    }
    let (b, k, l) = match hafnian::expand(a, n, loops, mult) {
        Ok(x) => x,
        Err(e) => return on_cpu(Err(e)),
    };
    match gpu::hafnian(&b, k, l.as_deref(), cancel) {
        Ok(r) => put_haf(env, Ok(r), atoms::gpu()),
        Err(gpu::Error::Unavailable(why)) => {
            let d = Term::map_from_pairs(env, &[(atoms::device().encode(env), atoms::gpu().encode(env)),
                                                (atoms::reason().encode(env), why.encode(env))]).unwrap();
            error(env, (atoms::unsupported_input(), d))
        }
        Err(gpu::Error::Cancelled) => error(env, atoms::cancelled()),
        Err(gpu::Error::NonFinite) => on_cpu(Err(hafnian::Error::NonFinite("output"))),
        Err(gpu::Error::BadShape(m)) => bad_shape(env, m),
    }
}

/// haf_result with the device in the info map
fn put_haf<'a>(env: Env<'a>, r: Result<hafnian::HafResult, hafnian::Error>, dev: Atom) -> Term<'a> {
    let t = haf_result(env, r);
    match t.decode::<(Atom, (Term, Term))>() {
        Ok((ok, (v, info))) if ok == atoms::ok() => (ok, (v, info.map_put(atoms::device().encode(env), dev.encode(env)).unwrap())).encode(env),
        _ => t,
    }
}

#[rustler::nif(schedule = "DirtyCpu")]
fn hafnian_repeated<'a>(env: Env<'a>, m: Term<'a>, mult: Vec<u32>, opts: Term<'a>) -> NifResult<Term<'a>> {
    let o = kernel_opts(opts)?;
    let (a, n) = match square(m) {
        Ok(x) => x,
        Err(e) => return Ok(bad_shape(env, &e)),
    };
    let cancel = cancelled_fn(&o);
    Ok(guarded(env, || haf_on(env, &a, n, None, &mult, &o, &cancel)))
}

/// loop_hafnian(M, Diag, Mult, Opts): the hafnian of M with its diagonal replaced by Diag (FS A.9)
#[rustler::nif(schedule = "DirtyCpu")]
fn loop_hafnian<'a>(env: Env<'a>, m: Term<'a>, diag: Term<'a>, mult: Vec<u32>, opts: Term<'a>) -> NifResult<Term<'a>> {
    let o = kernel_opts(opts)?;
    let (a, n) = match square(m) {
        Ok(x) => x,
        Err(e) => return Ok(bad_shape(env, &e)),
    };
    let d = match cvec(diag) {
        Ok(x) => x,
        Err(e) => return Ok(bad_shape(env, &e)),
    };
    let cancel = cancelled_fn(&o);
    Ok(guarded(env, || haf_on(env, &a, n, Some(&d), &mult, &o, &cancel)))
}

#[rustler::nif(schedule = "DirtyCpu")]
fn torontonian<'a>(env: Env<'a>, m: Term<'a>, opts: Term<'a>) -> NifResult<Term<'a>> {
    let o = kernel_opts(opts)?;
    let (a, n) = match square(m) {
        Ok(x) => x,
        Err(e) => return Ok(bad_shape(env, &e)),
    };
    let cancel = cancelled_fn(&o);
    Ok(guarded(env, || match toronto::torontonian(&a, n, o.threads, &cancel) {
        Ok(t) => {
            let info = Term::map_from_pairs(
                env,
                &[(atoms::scale().encode(env), t.scale.encode(env)), (atoms::terms().encode(env), t.terms.encode(env))],
            )
            .unwrap();
            (atoms::ok(), (t.value, info)).encode(env)
        }
        Err(toronto::Error::BadShape(m)) => bad_shape(env, m),
        Err(toronto::Error::TooLarge(c)) => {
            let d = Term::map_from_pairs(env, &[(atoms::size().encode(env), c.encode(env))]).unwrap();
            error(env, (atoms::dimension_limit(), d))
        }
        Err(toronto::Error::Cancelled) => error(env, atoms::cancelled()),
        Err(toronto::Error::NonFinite(w)) => {
            error(env, (atoms::non_finite(), if w == "input" { atoms::input() } else { atoms::output() }))
        }
        Err(toronto::Error::NotPositiveDefinite) => error(env, (atoms::non_physical_state(), atoms::not_positive_definite())),
    }))
}

fn rvec(term: Term) -> Result<Vec<f64>, String> {
    let (tag, len, bin): (Atom, usize, Binary) = term.decode().map_err(|_| "not an rvec".to_string())?;
    if tag != atoms::rvec() || bin.len() != 8 * len {
        return Err("not an rvec of its length".into());
    }
    Ok((0..len).map(|k| f64::from_le_bytes(bin[8 * k..8 * k + 8].try_into().unwrap())).collect())
}

fn rmat(term: Term) -> Result<(Vec<f64>, usize, usize), String> {
    let (tag, r, c, bin): (Atom, usize, usize, Binary) = term.decode().map_err(|_| "not an rmat".to_string())?;
    if tag != atoms::rmat() || bin.len() != 8 * r * c {
        return Err("not an rmat of its size".into());
    }
    Ok(((0..r * c).map(|k| f64::from_le_bytes(bin[8 * k..8 * k + 8].try_into().unwrap())).collect(), r, c))
}

fn put_rvec<'a>(env: Env<'a>, v: &[f64]) -> Term<'a> {
    let mut bin = rustler::OwnedBinary::new(v.len() * 8).expect("binary");
    for (k, x) in v.iter().enumerate() {
        bin.as_mut_slice()[8 * k..8 * k + 8].copy_from_slice(&x.to_le_bytes());
    }
    (atoms::rvec(), v.len(), bin.release(env)).encode(env)
}

fn put_rmat<'a>(env: Env<'a>, v: &[f64], r: usize, c: usize) -> Term<'a> {
    let mut bin = rustler::OwnedBinary::new(v.len() * 8).expect("binary");
    for (k, x) in v.iter().enumerate() {
        bin.as_mut_slice()[8 * k..8 * k + 8].copy_from_slice(&x.to_le_bytes());
    }
    (atoms::rmat(), r, c, bin.release(env)).encode(env)
}

/// mean (2m) and covariance (2m x 2m) of a Gaussian state, checked against each other
fn gauss(mean: Term, cov: Term) -> Result<(Vec<f64>, Vec<f64>, usize), String> {
    let mu = rvec(mean)?;
    let (sig, r, c) = rmat(cov)?;
    if r != c || r != mu.len() || r % 2 == 1 || r == 0 {
        return Err("mean of length 2m and covariance 2m x 2m".into());
    }
    if mu.iter().chain(&sig).any(|x| !x.is_finite()) {
        return Err("non-finite".into());
    }
    Ok((mu, sig, r / 2))
}

fn modes_ok(modes: &[usize], m: usize) -> bool {
    let mut s = modes.to_vec();
    s.sort();
    s.dedup();
    s.len() == modes.len() && modes.iter().all(|&j| j < m)
}

fn gauss_result<'a>(env: Env<'a>, r: Result<(Vec<f64>, Vec<f64>), gaussian::Error>) -> Term<'a> {
    match r {
        Ok((mu, sig)) => {
            let n = mu.len();
            (atoms::ok(), (put_rvec(env, &mu), put_rmat(env, &sig, n, n))).encode(env)
        }
        Err(gaussian::Error::BadShape(m)) => bad_shape(env, m),
        Err(gaussian::Error::NotSymplectic(d)) => error(env, (atoms::not_symplectic(), d)),
        Err(gaussian::Error::NonPhysical(l)) => error(env, (atoms::non_physical_state(), l)),
        Err(gaussian::Error::Cancelled) => error(env, atoms::cancelled()),
    }
}

/// gaussian_apply_symplectic(Mean, Cov, S, D, Modes, Tol) (FS 8.4, A.2); Tol from pq_nif.erl (physicality_tol)
#[rustler::nif]
fn gaussian_apply_symplectic_raw<'a>(
    env: Env<'a>,
    mean: Term<'a>,
    cov: Term<'a>,
    s: Term<'a>,
    d: Term<'a>,
    modes: Vec<usize>,
    tol: f64,
) -> NifResult<Term<'a>> {
    let ((mut mu, mut sig, m), (sm, r, c), dv) = match (gauss(mean, cov), rmat(s), rvec(d)) {
        (Ok(g), Ok(sm), Ok(dv)) => (g, sm, dv),
        _ => return Ok(bad_shape(env, "mean, covariance, S or D")),
    };
    if r != c || r != 2 * modes.len() || dv.len() != r || !modes_ok(&modes, m) {
        return Ok(bad_shape(env, "S is 2k x 2k and D has length 2k for k distinct modes"));
    }
    let res = gaussian::apply_symplectic(&mut mu, &mut sig, m, &sm, &dv, &modes, Some(tol)).map(|_| (mu, sig));
    Ok(gauss_result(env, res))
}

/// gaussian_apply_passive(Mean, Cov, U, Modes) (FS 8.4, A.3)
#[rustler::nif]
fn gaussian_apply_passive<'a>(env: Env<'a>, mean: Term<'a>, cov: Term<'a>, u: Term<'a>, modes: Vec<usize>) -> NifResult<Term<'a>> {
    let ((mut mu, mut sig, m), (uv, r, c)) = match (gauss(mean, cov), cmat(u)) {
        (Ok(g), Ok(x)) => (g, x),
        _ => return Ok(bad_shape(env, "mean, covariance or U")),
    };
    if r != c || r != modes.len() || !modes_ok(&modes, m) {
        return Ok(bad_shape(env, "U is k x k for k distinct modes"));
    }
    let sm = gaussian::passive_symplectic(&uv, r);
    let zero = vec![0.0; 2 * r];
    let res = gaussian::apply_symplectic(&mut mu, &mut sig, m, &sm, &zero, &modes, None).map(|_| (mu, sig));
    Ok(gauss_result(env, res))
}

/// gaussian_apply_loss(Mean, Cov, Mode, Eta, Hbar) (FS 8.4, A.6)
#[rustler::nif]
fn gaussian_apply_loss<'a>(env: Env<'a>, mean: Term<'a>, cov: Term<'a>, mode: usize, eta: f64, hbar: f64) -> NifResult<Term<'a>> {
    let (mut mu, mut sig, m) = match gauss(mean, cov) {
        Ok(g) => g,
        Err(e) => return Ok(bad_shape(env, &e)),
    };
    if !(0.0..=1.0).contains(&eta) {
        return Ok(bad_shape(env, "eta outside [0, 1]"));
    }
    let res = gaussian::apply_loss(&mut mu, &mut sig, m, mode, eta, hbar).map(|_| (mu, sig));
    Ok(gauss_result(env, res))
}

/// gaussian_apply_thermal_loss(Mean, Cov, Mode, Eta, Nth, Hbar) (Phase 4): loss to a thermal environment
#[rustler::nif]
fn gaussian_apply_thermal_loss<'a>(env: Env<'a>, mean: Term<'a>, cov: Term<'a>, mode: usize, eta: f64, nth: f64, hbar: f64) -> NifResult<Term<'a>> {
    let (mut mu, mut sig, m) = match gauss(mean, cov) {
        Ok(g) => g,
        Err(e) => return Ok(bad_shape(env, &e)),
    };
    if !(0.0..=1.0).contains(&eta) || nth.is_nan() || nth < 0.0 {
        return Ok(bad_shape(env, "eta outside [0, 1] or nth negative"));
    }
    let res = gaussian::apply_thermal_loss(&mut mu, &mut sig, m, mode, eta, nth, hbar).map(|_| (mu, sig));
    Ok(gauss_result(env, res))
}

/// gaussian_marginal(Mean, Cov, Modes) (FS 8.4)
#[rustler::nif]
fn gaussian_marginal<'a>(env: Env<'a>, mean: Term<'a>, cov: Term<'a>, modes: Vec<usize>) -> NifResult<Term<'a>> {
    let (mu, sig, m) = match gauss(mean, cov) {
        Ok(g) => g,
        Err(e) => return Ok(bad_shape(env, &e)),
    };
    if modes.is_empty() || !modes_ok(&modes, m) {
        return Ok(bad_shape(env, "distinct modes in range"));
    }
    Ok(gauss_result(env, Ok(gaussian::marginal(&mu, &sig, m, &modes))))
}

/// the smallest eigenvalue of Cov + i (hbar/2) Omega (A.12), for pq_state:check_physical/1
#[rustler::nif(schedule = "DirtyCpu")]
fn gaussian_physicality<'a>(env: Env<'a>, cov: Term<'a>, hbar: f64) -> NifResult<Term<'a>> {
    match rmat(cov) {
        Ok((sig, r, c)) if r == c && r % 2 == 0 && r > 0 => {
            Ok((atoms::ok(), gaussian::physicality(&sig, r / 2, hbar)).encode(env))
        }
        _ => Ok(bad_shape(env, "covariance 2m x 2m")),
    }
}

/// sample_gaussian(Mean, Cov, NShots, Detector, Hbar, Opts) (FS 8.4): {homodyne, Phi} measures x_Phi on every mode
/// (rotated into x by a phase -Phi); photon counting comes with Gaussian boson sampling (Phase 2).
#[rustler::nif(schedule = "DirtyCpu")]
fn sample_gaussian<'a>(
    env: Env<'a>,
    mean: Term<'a>,
    cov: Term<'a>,
    shots: usize,
    detector: Term<'a>,
    _hbar: f64,
    opts: Term<'a>,
) -> NifResult<Term<'a>> {
    let o = kernel_opts(opts)?;
    let (mut mu, mut sig, m) = match gauss(mean, cov) {
        Ok(g) => g,
        Err(e) => return Ok(bad_shape(env, &e)),
    };
    let seed: u64 = opt(opts, atoms::seed(), 0u64)?;
    let start: u64 = opt(opts, atoms::stream_start(), 0u64)?;
    if let Ok(tag) = detector.decode::<Atom>() {
        if tag == atoms::pnr() || tag == atoms::threshold() {
            let caps = gbs::Caps {
                max_photons: opt(opts, atoms::max_photons(), 16u32)?,
                max_per_mode: opt(opts, atoms::max_per_mode(), opt(opts, atoms::max_photons(), 16u32)?)?,
                max_clicks: opt(opts, atoms::max_clicks(), 20u32)?,
            };
            let cancel = cancelled_fn(&o);
            let thr = tag == atoms::threshold();
            let sref = stream_ref(opts)?;
            let mut guard = sref.as_ref().map(|r| r.0.lock().expect("stream"));
            let mut src = match guard.as_deref_mut() {
                Some(st) => rng::Source::Shared(st),
                None => rng::Source::Seeded { seed, start },
            };
            return Ok(guarded(env, || match gbs::sample_chain_rule(&mu, &sig, m, _hbar, thr, &caps, shots, &mut src, &cancel) {
                Ok((samples, lost)) => {
                    let mut bin = rustler::OwnedBinary::new(samples.len() * 2).expect("binary");
                    for (k, x) in samples.iter().enumerate() {
                        bin.as_mut_slice()[2 * k..2 * k + 2].copy_from_slice(&(*x as u16).to_le_bytes());
                    }
                    let info = Term::map_from_pairs(env, &[(atoms::truncated_mass().encode(env), lost.encode(env))]).unwrap();
                    (atoms::ok(), ((atoms::imat(), shots, m, bin.release(env)), info)).encode(env)
                }
                Err(e) => gbs_error(env, e),
            }));
        }
    }
    let phi = match detector.decode::<(Atom, f64)>() {
        Ok((tag, phi)) if tag == atoms::homodyne() => phi,
        _ => return Ok(error(env, (atoms::unsupported_input(), detector))),
    };
    if phi != 0.0 {
        let rot = C64::new((-phi).cos(), (-phi).sin());
        for j in 0..m {
            let sm = gaussian::passive_symplectic(&[rot], 1);
            gaussian::apply_symplectic(&mut mu, &mut sig, m, &sm, &[0.0, 0.0], &[j], None).expect("rotation");
        }
    }
    let cancel = cancelled_fn(&o);
    let sref = stream_ref(opts)?;
    let mut guard = sref.as_ref().map(|r| r.0.lock().expect("stream"));
    let mut src = match guard.as_deref_mut() {
        Some(st) => rng::Source::Shared(st),
        None => rng::Source::Seeded { seed, start },
    };
    Ok(guarded(env, || match gaussian::sample_homodyne(&mu, &sig, m, shots, &mut src, &cancel) {
        Ok(y) => (atoms::ok(), (put_rmat(env, &y, shots, m), Term::map_new(env))).encode(env),
        Err(gaussian::Error::NonPhysical(l)) => error(env, (atoms::non_physical_state(), l)),
        Err(gaussian::Error::Cancelled) => error(env, atoms::cancelled()),
        Err(_) => bad_shape(env, "state"),
    }))
}

fn put_cvec<'a>(env: Env<'a>, v: &[C64]) -> Term<'a> {
    let mut bin = rustler::OwnedBinary::new(v.len() * 16).expect("binary");
    for (k, z) in v.iter().enumerate() {
        bin.as_mut_slice()[16 * k..16 * k + 8].copy_from_slice(&z.re.to_le_bytes());
        bin.as_mut_slice()[16 * k + 8..16 * k + 16].copy_from_slice(&z.im.to_le_bytes());
    }
    (atoms::cvec(), v.len(), bin.release(env)).encode(env)
}

/// the amplitudes of a pure state with its basis, checked against NModes and Cutoff (FS 3.4, FR-F04)
fn fock_state(amps: Term, n_modes: usize, cutoff: usize) -> Result<(Vec<C64>, fockstate::Basis), String> {
    let v = cvec(amps)?;
    if n_modes == 0 || fockstate::Basis::dim(n_modes, cutoff) != v.len() as u64 {
        return Err(format!("{} amplitudes for {n_modes} modes and cutoff {cutoff}", v.len()));
    }
    Ok((v, fockstate::Basis::new(n_modes, cutoff)))
}

fn fock_error<'a>(env: Env<'a>, e: fockstate::Error) -> Term<'a> {
    match e {
        fockstate::Error::BadShape(m) => bad_shape(env, m),
        fockstate::Error::Internal(m) => error(env, (atoms::pq_bug(), m)),
        fockstate::Error::TooLarge => error(env, (atoms::dimension_limit(), atoms::size())),
    }
}

macro_rules! fock_args {
    ($env:expr, $amps:expr, $n:expr, $c:expr, $modes:expr) => {
        match fock_state($amps, $n, $c) {
            Ok((v, b)) if $modes.iter().all(|&m: &usize| m < $n) => (v, b),
            Ok(_) => return Ok(bad_shape($env, "mode out of range")),
            Err(e) => return Ok(bad_shape($env, &e)),
        }
    };
}

#[rustler::nif(schedule = "DirtyCpu")]
#[allow(clippy::too_many_arguments)] // FS 8.4's signature
fn fock_apply_beamsplitter<'a>(env: Env<'a>, amps: Term<'a>, theta: f64, phi: f64, m1: usize, m2: usize, n: usize, c: usize) -> NifResult<Term<'a>> {
    let (mut v, b) = fock_args!(env, amps, n, c, [m1, m2]);
    if m1 == m2 {
        return Ok(bad_shape(env, "two distinct modes"));
    }
    Ok(match fockstate::beamsplitter(&b, &mut v, theta, phi, m1, m2) {
        Ok(()) => (atoms::ok(), put_cvec(env, &v)).encode(env),
        Err(e) => fock_error(env, e),
    })
}

#[rustler::nif(schedule = "DirtyCpu")]
fn fock_apply_phaseshift<'a>(env: Env<'a>, amps: Term<'a>, phi: f64, mode: usize, n: usize, c: usize) -> NifResult<Term<'a>> {
    let (mut v, b) = fock_args!(env, amps, n, c, [mode]);
    fockstate::phaseshift(&b, &mut v, phi, mode);
    Ok((atoms::ok(), put_cvec(env, &v)).encode(env))
}

#[rustler::nif(schedule = "DirtyCpu")]
fn fock_apply_kerr<'a>(env: Env<'a>, amps: Term<'a>, kappa: f64, mode: usize, n: usize, c: usize) -> NifResult<Term<'a>> {
    let (mut v, b) = fock_args!(env, amps, n, c, [mode]);
    fockstate::kerr(&b, &mut v, kappa, mode);
    Ok((atoms::ok(), put_cvec(env, &v)).encode(env))
}

#[rustler::nif(schedule = "DirtyCpu")]
fn fock_apply_passive<'a>(env: Env<'a>, amps: Term<'a>, u: Term<'a>, modes: Vec<usize>, n: usize, c: usize) -> NifResult<Term<'a>> {
    let (mut v, b) = fock_args!(env, amps, n, c, modes);
    let (uv, r, cc) = match cmat(u) {
        Ok(x) => x,
        Err(e) => return Ok(bad_shape(env, &e)),
    };
    if r != cc || r != modes.len() || !modes_ok(&modes, n) {
        return Ok(bad_shape(env, "U is k x k for k distinct modes"));
    }
    Ok(match fockstate::passive(&b, &mut v, &uv, &modes) {
        Ok(()) => (atoms::ok(), put_cvec(env, &v)).encode(env),
        Err(e) => fock_error(env, e),
    })
}

#[rustler::nif(schedule = "DirtyCpu")]
fn fock_apply_displacement<'a>(env: Env<'a>, amps: Term<'a>, r: f64, phi: f64, mode: usize, n: usize, c: usize) -> NifResult<Term<'a>> {
    let (mut v, b) = fock_args!(env, amps, n, c, [mode]);
    let deficit = fockstate::displacement(&b, &mut v, r, phi, mode);
    Ok((atoms::ok(), (put_cvec(env, &v), deficit)).encode(env))
}

#[rustler::nif(schedule = "DirtyCpu")]
fn fock_apply_squeezing<'a>(env: Env<'a>, amps: Term<'a>, r: f64, phi: f64, mode: usize, n: usize, c: usize) -> NifResult<Term<'a>> {
    let (mut v, b) = fock_args!(env, amps, n, c, [mode]);
    Ok(match fockstate::squeezing(&b, &mut v, r, phi, mode) {
        Ok(deficit) => (atoms::ok(), (put_cvec(env, &v), deficit)).encode(env),
        Err(e) => fock_error(env, e),
    })
}

/// fock_pnr_probabilities(State, Modes, NModes, Cutoff) -> [{Pattern, Prob}] (FR-F03), pure states
#[rustler::nif(schedule = "DirtyCpu")]
fn fock_pnr_probabilities<'a>(env: Env<'a>, amps: Term<'a>, modes: Vec<usize>, n: usize, c: usize) -> NifResult<Term<'a>> {
    if let Ok((rho, r, cc)) = cmat(amps) {
        if r != cc || n == 0 || fockstate::Basis::dim(n, c) != r as u64 || modes.is_empty() || !modes_ok(&modes, n) {
            return Ok(bad_shape(env, "density matrix D x D and distinct modes"));
        }
        let b = fockstate::Basis::new(n, c);
        return Ok((atoms::ok(), fockstate::dm::pnr_probabilities(&b, &rho, &modes)).encode(env));
    }
    let (v, b) = fock_args!(env, amps, n, c, modes);
    if modes.is_empty() || !modes_ok(&modes, n) {
        return Ok(bad_shape(env, "distinct modes in range"));
    }
    Ok((atoms::ok(), fockstate::pnr_probabilities(&b, &v, &modes)).encode(env))
}

/// unitary_decompose(U) -> {Mesh, Phases} (FR-C10, AN 9): Mesh = [{M, M+1, Theta, Phi}] in application order
#[rustler::nif(schedule = "DirtyCpu")]
fn unitary_decompose<'a>(env: Env<'a>, u: Term<'a>) -> NifResult<Term<'a>> {
    let (uv, r, c) = match cmat(u) {
        Ok(x) => x,
        Err(e) => return Ok(bad_shape(env, &e)),
    };
    if r != c {
        return Ok(bad_shape(env, "a square unitary"));
    }
    let (bs, phases) = mesh::decompose(&uv, r);
    let list: Vec<(usize, usize, f64, f64)> = bs.iter().map(|&(m, t, p)| (m, m + 1, t, p)).collect();
    Ok((atoms::ok(), (list, put_rvec(env, &phases))).encode(env))
}

/// sample_categorical(Probs, NShots, Opts): one uniform per shot from stream (seed, stream_start + i), the
/// categorical draw of AN 5.1 (Opts: seed, stream_start); the drawn indices
#[rustler::nif(schedule = "DirtyCpu")]
fn sample_categorical<'a>(env: Env<'a>, probs: Term<'a>, shots: usize, opts: Term<'a>) -> NifResult<Term<'a>> {
    let p = match rvec(probs) {
        Ok(p) if !p.is_empty() && p.iter().all(|x| x.is_finite() && *x >= 0.0) => p,
        _ => return Ok(bad_shape(env, "non-negative probabilities")),
    };
    let seed: u64 = opt(opts, atoms::seed(), 0u64)?;
    let start: u64 = opt(opts, atoms::stream_start(), 0u64)?;
    let sref = stream_ref(opts)?;
    let mut guard = sref.as_ref().map(|r| r.0.lock().expect("stream"));
    let mut src = match guard.as_deref_mut() {
        Some(st) => rng::Source::Shared(st),
        None => rng::Source::Seeded { seed, start },
    };
    let out: Vec<usize> = (0..shots).map(|i| src.with_shot(i as u64, |st| boson::categorical(&p, st.uniform()))).collect();
    Ok((atoms::ok(), out).encode(env))
}

fn gbs_error<'a>(env: Env<'a>, e: gbs::Error) -> Term<'a> {
    match e {
        gbs::Error::BadShape(m) => bad_shape(env, m),
        gbs::Error::NegativeProbability(p) => error(env, (atoms::negative_probability(), p)),
        gbs::Error::NonPhysical(w) => error(env, (atoms::non_physical_state(), w.to_string())),
        gbs::Error::Cancelled => error(env, atoms::cancelled()),
    }
}

/// gaussian_to_amat(Mean, Cov, Hbar) -> {A, Gamma, Norm} (FS 8.4, A.9)
#[rustler::nif(schedule = "DirtyCpu")]
fn gaussian_to_amat<'a>(env: Env<'a>, mean: Term<'a>, cov: Term<'a>, hbar: f64) -> NifResult<Term<'a>> {
    let (mu, sig, m) = match gauss(mean, cov) {
        Ok(g) => g,
        Err(e) => return Ok(bad_shape(env, &e)),
    };
    Ok(match gbs::amat(&mu, &sig, m, hbar) {
        Ok(am) => {
            let n = 2 * m;
            let a: Vec<C64> = (0..n * n).map(|k| C64::new(am.a[(k / n, k % n)].re, am.a[(k / n, k % n)].im)).collect();
            let g: Vec<C64> = am.gamma.iter().map(|z| C64::new(z.re, z.im)).collect();
            let mut bin = rustler::OwnedBinary::new(a.len() * 16).expect("binary");
            for (k, z) in a.iter().enumerate() {
                bin.as_mut_slice()[16 * k..16 * k + 8].copy_from_slice(&z.re.to_le_bytes());
                bin.as_mut_slice()[16 * k + 8..16 * k + 16].copy_from_slice(&z.im.to_le_bytes());
            }
            let amat = (atoms::cmat(), n, n, bin.release(env));
            (atoms::ok(), (amat, put_cvec(env, &g), am.norm)).encode(env)
        }
        Err(e) => gbs_error(env, e),
    })
}

/// gaussian_probability(Mean, Cov, Hbar, Pattern, Detector): P(pattern) for pnr (A.9) or threshold (A.10)
#[rustler::nif(schedule = "DirtyCpu")]
fn gaussian_probability<'a>(env: Env<'a>, mean: Term<'a>, cov: Term<'a>, hbar: f64, pattern: Vec<u32>, detector: Atom) -> NifResult<Term<'a>> {
    let (mu, sig, m) = match gauss(mean, cov) {
        Ok(g) => g,
        Err(e) => return Ok(bad_shape(env, &e)),
    };
    if pattern.len() != m {
        return Ok(bad_shape(env, "one count per mode"));
    }
    let never = || false;
    let r = gbs::amat(&mu, &sig, m, hbar).and_then(|am| {
        if detector == atoms::threshold() {
            gbs::threshold_probability(&am, &pattern, &never)
        } else {
            gbs::pnr_probability(&am, &pattern, &never)
        }
    });
    Ok(match r {
        Ok(p) => (atoms::ok(), p).encode(env),
        Err(e) => gbs_error(env, e),
    })
}

fn put_cmat<'a>(env: Env<'a>, v: &[C64], r: usize, c: usize) -> Term<'a> {
    let mut bin = rustler::OwnedBinary::new(v.len() * 16).expect("binary");
    for (k, z) in v.iter().enumerate() {
        bin.as_mut_slice()[16 * k..16 * k + 8].copy_from_slice(&z.re.to_le_bytes());
        bin.as_mut_slice()[16 * k + 8..16 * k + 16].copy_from_slice(&z.im.to_le_bytes());
    }
    (atoms::cmat(), r, c, bin.release(env)).encode(env)
}

/// fock_dm_apply_*(Rho, ...) (FS 8.4, AN 7.5): one entry point, the operation as a tuple; returns {Rho, Deficit}
/// (the trace deficit of displacement and squeezing, 0 otherwise)
#[rustler::nif(schedule = "DirtyCpu")]
fn fock_dm_apply_raw<'a>(env: Env<'a>, rho: Term<'a>, op: Term<'a>, n: usize, c: usize) -> NifResult<Term<'a>> {
    let (mut r, d, dc) = match cmat(rho) {
        Ok(x) => x,
        Err(e) => return Ok(bad_shape(env, &e)),
    };
    if d != dc || n == 0 || fockstate::Basis::dim(n, c) != d as u64 {
        return Ok(bad_shape(env, "density matrix D x D for NModes and Cutoff"));
    }
    let b = fockstate::Basis::new(n, c);
    let tag: Atom = rustler::types::tuple::get_tuple(op)?.first().ok_or(rustler::Error::BadArg)?.decode()?;
    let in_range = |ms: &[usize]| ms.iter().all(|&m| m < n);
    let res: Result<f64, fockstate::Error> = if tag == atoms::beamsplitter() {
        let (_, t, p, m1, m2): (Atom, f64, f64, usize, usize) = op.decode()?;
        if !in_range(&[m1, m2]) || m1 == m2 { return Ok(bad_shape(env, "modes")); }
        match fockplan::Plan::beamsplitter(&b, t, p, m1, m2) { Ok(pl) => fockstate::dm::unitary_like(&b, &mut r, |v| { pl.apply(v); Ok(()) }), Err(e) => Err(e) }
    } else if tag == atoms::phaseshift() {
        let (_, p, m): (Atom, f64, usize) = op.decode()?;
        if !in_range(&[m]) { return Ok(bad_shape(env, "mode")); }
        { let pl = fockplan::Plan::phaseshift(&b, p, m); fockstate::dm::unitary_like(&b, &mut r, |v| { pl.apply(v); Ok(()) }) }
    } else if tag == atoms::kerr() {
        let (_, k, m): (Atom, f64, usize) = op.decode()?;
        if !in_range(&[m]) { return Ok(bad_shape(env, "mode")); }
        { let pl = fockplan::Plan::kerr(&b, k, m); fockstate::dm::unitary_like(&b, &mut r, |v| { pl.apply(v); Ok(()) }) }
    } else if tag == atoms::passive() {
        let (_, u, ms): (Atom, Term, Vec<usize>) = op.decode()?;
        let (uv, ur, uc) = match cmat(u) { Ok(x) => x, Err(e) => return Ok(bad_shape(env, &e)) };
        if ur != uc || ur != ms.len() || !modes_ok(&ms, n) { return Ok(bad_shape(env, "U is k x k for k distinct modes")); }
        match fockplan::Plan::passive(&b, &uv, &ms) { Ok(pl) => fockstate::dm::unitary_like(&b, &mut r, |v| { pl.apply(v); Ok(()) }), Err(e) => Err(e) }
    } else if tag == atoms::displacement() {
        let (_, rr, p, m): (Atom, f64, f64, usize) = op.decode()?;
        if !in_range(&[m]) { return Ok(bad_shape(env, "mode")); }
        { let pl = fockplan::Plan::displacement(&b, rr, p, m); fockstate::dm::unitary_like(&b, &mut r, |v| { pl.apply(v); Ok(()) }) }
    } else if tag == atoms::squeezing() {
        let (_, rr, p, m): (Atom, f64, f64, usize) = op.decode()?;
        if !in_range(&[m]) { return Ok(bad_shape(env, "mode")); }
        match fockplan::Plan::squeezing(&b, rr, p, m) { Ok(pl) => fockstate::dm::unitary_like(&b, &mut r, |v| { pl.apply(v); Ok(()) }), Err(e) => Err(e) }
    } else if tag == atoms::loss() {
        let (_, eta, m): (Atom, f64, usize) = op.decode()?;
        if !in_range(&[m]) || !(0.0..=1.0).contains(&eta) { return Ok(bad_shape(env, "mode or eta")); }
        r = fockstate::dm::loss(&b, &r, eta, m);
        Ok(0.0)
    } else if tag == atoms::thermal_loss() {
        let (_, eta, nth, m): (Atom, f64, f64, usize) = op.decode()?;
        if !in_range(&[m]) || !(0.0..=1.0).contains(&eta) || nth.is_nan() || nth < 0.0 { return Ok(bad_shape(env, "mode, eta or nth")); }
        let (out, def) = fockstate::dm::thermal_loss(&b, &r, eta, nth, m);
        r = out;
        Ok(def)
    } else {
        return Err(rustler::Error::BadArg);
    };
    Ok(match res {
        Ok(def) => (atoms::ok(), (put_cmat(env, &r, d, d), def)).encode(env),
        Err(e) => fock_error(env, e),
    })
}

/// gaussian_measure_homodyne(Mean, Cov, Mode, Phi, Hbar, Opts) -> {Outcome, Mean, Cov} (FS 8.4, A.7, FR-G08).
/// Opts: fix_outcome, or seed and stream.
#[rustler::nif]
fn gaussian_measure_homodyne<'a>(env: Env<'a>, mean: Term<'a>, cov: Term<'a>, mode: usize, phi: f64, _hbar: f64, opts: Term<'a>) -> NifResult<Term<'a>> {
    let (mu, sig, m) = match gauss(mean, cov) {
        Ok(g) => g,
        Err(e) => return Ok(bad_shape(env, &e)),
    };
    if m < 2 {
        return Ok(bad_shape(env, "a mode must remain after the measurement"));
    }
    let fixed: Option<f64> = match opts.map_get(atoms::fix_outcome()) {
        Ok(t) => Some(t.decode()?),
        Err(_) => None,
    };
    let seed: u64 = opt(opts, atoms::seed(), 0u64)?;
    let stream: u64 = opt(opts, atoms::stream(), 0u64)?;
    let sref = stream_ref(opts)?;
    let mut guard = sref.as_ref().map(|r| r.0.lock().expect("stream"));
    let mut src = match guard.as_deref_mut() {
        Some(st) => rng::Source::Shared(st),
        None => rng::Source::Seeded { seed, start: stream },
    };
    Ok(match gaussian::measure_homodyne(&mu, &sig, m, mode, phi, fixed, &mut src) {
        Ok((y, mu2, sig2)) => {
            let n = mu2.len();
            (atoms::ok(), (y, put_rvec(env, &mu2), put_rmat(env, &sig2, n, n))).encode(env)
        }
        Err(gaussian::Error::NonPhysical(v)) => error(env, (atoms::singular_matrix(), v)),
        Err(_) => bad_shape(env, "mean, covariance or mode"),
    })
}

/// fock_measure_pnr(State, Modes, Outcome, NModes, Cutoff) -> {Prob, ConditionalState} (FS 8.4, FR-M07): the
/// state projected onto Outcome on Modes and renormalised; the measured modes stay in the state, holding their
/// outcome (no renumbering). A pure state (cvec) or a density matrix (cmat).
#[rustler::nif(schedule = "DirtyCpu")]
fn fock_measure_pnr<'a>(env: Env<'a>, state: Term<'a>, modes: Vec<usize>, outcome: Vec<u32>, n: usize, c: usize) -> NifResult<Term<'a>> {
    if modes.is_empty() || modes.len() != outcome.len() || !modes_ok(&modes, n) {
        return Ok(bad_shape(env, "distinct modes in range, one outcome each"));
    }
    if let Ok((mut rho, d, dc)) = cmat(state) {
        if d != dc || fockstate::Basis::dim(n, c) != d as u64 {
            return Ok(bad_shape(env, "density matrix D x D"));
        }
        let b = fockstate::Basis::new(n, c);
        let keep: Vec<bool> = b.patterns.iter().map(|p| modes.iter().zip(&outcome).all(|(&m, &o)| p[m] == o)).collect();
        let prob = (0..d).filter(|&i| keep[i]).map(|i| rho[i * d + i].re).sum::<f64>();
        for i in 0..d {
            for j in 0..d {
                rho[i * d + j] = if keep[i] && keep[j] && prob > 0.0 { rho[i * d + j].scale(1.0 / prob) } else { C64::ZERO };
            }
        }
        return Ok((atoms::ok(), (prob, put_cmat(env, &rho, d, d))).encode(env));
    }
    let (mut v, b) = fock_args!(env, state, n, c, modes);
    let keep: Vec<bool> = b.patterns.iter().map(|p| modes.iter().zip(&outcome).all(|(&m, &o)| p[m] == o)).collect();
    let prob: f64 = v.iter().zip(&keep).filter(|(_, &k)| k).map(|(a, _)| a.re * a.re + a.im * a.im).sum();
    let norm = prob.sqrt();
    for (a, &k) in v.iter_mut().zip(&keep) {
        *a = if k && norm > 0.0 { a.scale(1.0 / norm) } else { C64::ZERO };
    }
    Ok((atoms::ok(), (prob, put_cvec(env, &v))).encode(env))
}

/// fock_apply_loss_trajectory(Amps, Eta, Mode, NModes, Cutoff, Opts) -> {Amps, Lost} (FR-F05 trajectory mode):
/// one uniform from Opts stream_ref (or stream (seed, stream)) draws the lost-photon count
#[rustler::nif(schedule = "DirtyCpu")]
fn fock_apply_loss_trajectory<'a>(env: Env<'a>, amps: Term<'a>, eta: f64, mode: usize, n: usize, c: usize, opts: Term<'a>) -> NifResult<Term<'a>> {
    let (mut v, b) = fock_args!(env, amps, n, c, [mode]);
    if !(0.0..=1.0).contains(&eta) {
        return Ok(bad_shape(env, "eta outside [0, 1]"));
    }
    let seed: u64 = opt(opts, atoms::seed(), 0u64)?;
    let stream: u64 = opt(opts, atoms::stream(), 0u64)?;
    let sref = stream_ref(opts)?;
    let mut guard = sref.as_ref().map(|r| r.0.lock().expect("stream"));
    let mut src = match guard.as_deref_mut() {
        Some(st) => rng::Source::Shared(st),
        None => rng::Source::Seeded { seed, start: stream },
    };
    let u = src.with_shot(0, |st| st.uniform());
    let lost = fockstate::loss_trajectory(&b, &mut v, eta, mode, u);
    Ok((atoms::ok(), (put_cvec(env, &v), lost)).encode(env))
}

/// boson_partial_probability(U, Input, Output, Gram) -> P (Phase 4, FS 15 item 4): the probability of Output for
/// photons whose internal states have the Gram matrix Gram (n x n, photons in input-mode order); n! permanents
#[rustler::nif(schedule = "DirtyCpu")]
fn boson_partial_probability<'a>(env: Env<'a>, u: Term<'a>, input: Vec<u32>, output: Vec<u32>, gram: Term<'a>) -> NifResult<Term<'a>> {
    let (a, rows, cols) = match cmat(u) { Ok(x) => x, Err(e) => return Ok(bad_shape(env, &e)) };
    let (g, gr, gc) = match cmat(gram) { Ok(x) => x, Err(e) => return Ok(bad_shape(env, &e)) };
    let n: usize = input.iter().map(|&x| x as usize).sum();
    if rows != cols || input.len() != rows || output.len() != rows || gr != n || gc != n || n > 12 {
        return Ok(bad_shape(env, "a square unitary, one occupation per mode, an n x n Gram matrix, n <= 12"));
    }
    Ok(match boson::partial_probability(&a, rows, &input, &output, &g) {
        Ok(p) => (atoms::ok(), p).encode(env),
        Err(_) => bad_shape(env, "input, output and Gram matrix"),
    })
}

/// Photon-number blocks (Phase 4, FS 15 item 6; internal, fockdmb.rs): a density matrix as [{N1, N2, Binary}], each
/// block d_N1 x d_N2 complex row-major little-endian; zero blocks absent
fn get_blocks(term: Term, b: &fockstate::Basis) -> Result<fockdmb::Blocks, String> {
    let list: Vec<(usize, usize, Binary)> = term.decode().map_err(|_| "not a block list".to_string())?;
    let mut out = fockdmb::Blocks::empty(b);
    let k = b.cutoff + 1;
    for (a, c, bin) in list {
        if a >= k || c >= k || bin.len() != 16 * out.sizes[a] * out.sizes[c] {
            return Err(format!("block ({a}, {c}) of {} bytes", bin.len()));
        }
        let f = |x: usize| f64::from_le_bytes(bin[8 * x..8 * x + 8].try_into().unwrap());
        out.blocks[a * k + c] = Some((0..out.sizes[a] * out.sizes[c]).map(|e| C64::new(f(2 * e), f(2 * e + 1))).collect());
    }
    Ok(out)
}

fn put_blocks<'a>(env: Env<'a>, blk: &fockdmb::Blocks) -> Term<'a> {
    let k = blk.sizes.len();
    let mut items: Vec<Term<'a>> = Vec::new();
    for a in 0..k {
        for c in 0..k {
            if let Some(v) = &blk.blocks[a * k + c] {
                let mut bin = rustler::OwnedBinary::new(v.len() * 16).expect("binary");
                for (x, z) in v.iter().enumerate() {
                    bin.as_mut_slice()[16 * x..16 * x + 8].copy_from_slice(&z.re.to_le_bytes());
                    bin.as_mut_slice()[16 * x + 8..16 * x + 16].copy_from_slice(&z.im.to_le_bytes());
                }
                items.push((a, c, bin.release(env)).encode(env));
            }
        }
    }
    items.encode(env)
}

fn dmb_basis(n: usize, c: usize) -> Option<fockstate::Basis> {
    if n == 0 || fockstate::Basis::dim(n, c) > 50_000_000 { None } else { Some(fockstate::Basis::new(n, c)) }
}

/// fock_dmb_from(State, N, C): blocks from amplitudes (cvec) or a full matrix (cmat)
#[rustler::nif(schedule = "DirtyCpu")]
fn fock_dmb_from<'a>(env: Env<'a>, state: Term<'a>, n: usize, c: usize) -> NifResult<Term<'a>> {
    let Some(b) = dmb_basis(n, c) else { return Ok(bad_shape(env, "modes and cutoff")) };
    let d = b.patterns.len();
    if let Ok(v) = cvec(state) {
        if v.len() != d { return Ok(bad_shape(env, "amplitudes for NModes and Cutoff")); }
        return Ok((atoms::ok(), put_blocks(env, &fockdmb::Blocks::from_pure(&b, &v))).encode(env));
    }
    match cmat(state) {
        Ok((r, rr, cc)) if rr == d && cc == d => Ok((atoms::ok(), put_blocks(env, &fockdmb::Blocks::from_dense(&b, &r))).encode(env)),
        _ => Ok(bad_shape(env, "a cvec or a D x D cmat")),
    }
}

/// fock_dmb_to_dense(Blocks, N, C) -> cmat (D x D)
#[rustler::nif(schedule = "DirtyCpu")]
fn fock_dmb_to_dense<'a>(env: Env<'a>, blocks: Term<'a>, n: usize, c: usize) -> NifResult<Term<'a>> {
    let Some(b) = dmb_basis(n, c) else { return Ok(bad_shape(env, "modes and cutoff")) };
    let blk = match get_blocks(blocks, &b) { Ok(x) => x, Err(e) => return Ok(bad_shape(env, &e)) };
    let d = b.patterns.len();
    Ok((atoms::ok(), put_cmat(env, &blk.to_dense(d), d, d)).encode(env))
}

/// fock_dmb_apply(Blocks, Op, N, C) -> {Blocks, Deficit}: the operations of fock_dm_apply_raw on blocks
#[rustler::nif(schedule = "DirtyCpu")]
fn fock_dmb_apply<'a>(env: Env<'a>, blocks: Term<'a>, op: Term<'a>, n: usize, c: usize) -> NifResult<Term<'a>> {
    let Some(b) = dmb_basis(n, c) else { return Ok(bad_shape(env, "modes and cutoff")) };
    let mut r = match get_blocks(blocks, &b) { Ok(x) => x, Err(e) => return Ok(bad_shape(env, &e)) };
    let tag: Atom = rustler::types::tuple::get_tuple(op)?.first().ok_or(rustler::Error::BadArg)?.decode()?;
    let in_range = |ms: &[usize]| ms.iter().all(|&m| m < n);
    let res: Result<f64, fockstate::Error> = if tag == atoms::beamsplitter() {
        let (_, t, p, m1, m2): (Atom, f64, f64, usize, usize) = op.decode()?;
        if !in_range(&[m1, m2]) || m1 == m2 { return Ok(bad_shape(env, "modes")); }
        fockplan::Plan::beamsplitter(&b, t, p, m1, m2).and_then(|pl| r.unitary_plan(&b, &pl))
    } else if tag == atoms::phaseshift() {
        let (_, p, m): (Atom, f64, usize) = op.decode()?;
        if !in_range(&[m]) { return Ok(bad_shape(env, "mode")); }
        r.unitary_plan(&b, &fockplan::Plan::phaseshift(&b, p, m))
    } else if tag == atoms::kerr() {
        let (_, k, m): (Atom, f64, usize) = op.decode()?;
        if !in_range(&[m]) { return Ok(bad_shape(env, "mode")); }
        r.unitary_plan(&b, &fockplan::Plan::kerr(&b, k, m))
    } else if tag == atoms::passive() {
        let (_, u, ms): (Atom, Term, Vec<usize>) = op.decode()?;
        let (uv, ur, uc) = match cmat(u) { Ok(x) => x, Err(e) => return Ok(bad_shape(env, &e)) };
        if ur != uc || ur != ms.len() || !modes_ok(&ms, n) { return Ok(bad_shape(env, "U is k x k for k distinct modes")); }
        fockplan::Plan::passive(&b, &uv, &ms).and_then(|pl| r.unitary_plan(&b, &pl))
    } else if tag == atoms::displacement() {
        let (_, rr, p, m): (Atom, f64, f64, usize) = op.decode()?;
        if !in_range(&[m]) { return Ok(bad_shape(env, "mode")); }
        r.unitary_plan(&b, &fockplan::Plan::displacement(&b, rr, p, m))
    } else if tag == atoms::squeezing() {
        let (_, rr, p, m): (Atom, f64, f64, usize) = op.decode()?;
        if !in_range(&[m]) { return Ok(bad_shape(env, "mode")); }
        fockplan::Plan::squeezing(&b, rr, p, m).and_then(|pl| r.unitary_plan(&b, &pl))
    } else if tag == atoms::loss() {
        let (_, eta, m): (Atom, f64, usize) = op.decode()?;
        if !in_range(&[m]) || !(0.0..=1.0).contains(&eta) { return Ok(bad_shape(env, "mode or eta")); }
        r = r.loss(&b, eta, m);
        Ok(0.0)
    } else if tag == atoms::thermal_loss() {
        let (_, eta, nth, m): (Atom, f64, f64, usize) = op.decode()?;
        if !in_range(&[m]) || !(0.0..=1.0).contains(&eta) || nth.is_nan() || nth < 0.0 { return Ok(bad_shape(env, "mode, eta or nth")); }
        let (out, def) = r.thermal_loss(&b, eta, nth, m);
        r = out;
        Ok(def)
    } else {
        return Err(rustler::Error::BadArg);
    };
    Ok(match res {
        Ok(def) => (atoms::ok(), (put_blocks(env, &r), def, r.entries())).encode(env),
        Err(e) => fock_error(env, e),
    })
}

/// fock_dmb_pnr_probabilities(Blocks, Modes, N, C) -> [{Pattern, Prob}] (FR-F03 on blocks)
#[rustler::nif(schedule = "DirtyCpu")]
fn fock_dmb_pnr_probabilities<'a>(env: Env<'a>, blocks: Term<'a>, modes: Vec<usize>, n: usize, c: usize) -> NifResult<Term<'a>> {
    let Some(b) = dmb_basis(n, c) else { return Ok(bad_shape(env, "modes and cutoff")) };
    if modes.is_empty() || !modes_ok(&modes, n) { return Ok(bad_shape(env, "distinct modes in range")); }
    let blk = match get_blocks(blocks, &b) { Ok(x) => x, Err(e) => return Ok(bad_shape(env, &e)) };
    let diag: Vec<C64> = blk.diagonal().into_iter().map(|x| C64::new(x.max(0.0).sqrt(), 0.0)).collect();
    Ok((atoms::ok(), fockstate::pnr_probabilities(&b, &diag, &modes)).encode(env))
}

/// fock_dmb_measure_pnr(Blocks, Modes, Outcome, N, C) -> {Prob, Blocks} (FR-M07 on blocks)
#[rustler::nif(schedule = "DirtyCpu")]
fn fock_dmb_measure_pnr<'a>(env: Env<'a>, blocks: Term<'a>, modes: Vec<usize>, outcome: Vec<u32>, n: usize, c: usize) -> NifResult<Term<'a>> {
    let Some(b) = dmb_basis(n, c) else { return Ok(bad_shape(env, "modes and cutoff")) };
    if modes.is_empty() || modes.len() != outcome.len() || !modes_ok(&modes, n) {
        return Ok(bad_shape(env, "distinct modes in range, one outcome each"));
    }
    let mut blk = match get_blocks(blocks, &b) { Ok(x) => x, Err(e) => return Ok(bad_shape(env, &e)) };
    let prob = blk.measure(&b, &modes, &outcome);
    Ok((atoms::ok(), (prob, put_blocks(env, &blk))).encode(env))
}

/// fock_adjoint_gradient(Amps, Gates, Terms, NModes, Cutoff) -> {TermValues, GateGradients} (Phase 4, FS 15 item 3):
/// the gates as {beamsplitter, T, P, M1, M2}, {phaseshift, P, M}, {kerr, K, M}, {passive, U, Ms},
/// {displacement, R, P, M}, {squeezing, R, P, M}; the terms {probability, W, Modes, Pattern} or {photons, W, Modes};
/// the gradient of sum W f, one list per gate in its parameters' order (fockgrad.rs)
#[rustler::nif(schedule = "DirtyCpu")]
fn fock_adjoint_gradient<'a>(env: Env<'a>, amps: Term<'a>, gates: Vec<Term<'a>>, terms: Vec<Term<'a>>, n: usize, c: usize) -> NifResult<Term<'a>> {
    let (v, b) = fock_args!(env, amps, n, c, [0usize]);
    let mut gs = Vec::with_capacity(gates.len());
    for op in gates {
        match decode_gate(op, n)? {
            Ok(g) => gs.push(g),
            Err(m) => return Ok(bad_shape(env, m)),
        }
    }
    let ts = match decode_terms(terms, n)? {
        Ok(t) => t,
        Err(m) => return Ok(bad_shape(env, m)),
    };
    Ok(match fockgrad::adjoint(&b, &v, &gs, &ts) {
        Ok((values, grads)) => (atoms::ok(), (values, grads)).encode(env),
        Err(e) => fock_error(env, e),
    })
}

/// a gate tuple of the adjoint NIFs: Ok(Err(message)) for a bad shape
fn decode_gate(op: Term, n: usize) -> NifResult<Result<fockgrad::Gate, &'static str>> {
    let tag: Atom = rustler::types::tuple::get_tuple(op)?.first().ok_or(rustler::Error::BadArg)?.decode()?;
    let in_range = |ms: &[usize]| ms.iter().all(|&m| m < n);
    Ok(if tag == atoms::beamsplitter() {
        let (_, theta, phi, ma, mb): (Atom, f64, f64, usize, usize) = op.decode()?;
        if !in_range(&[ma, mb]) || ma == mb { Err("modes") } else { Ok(fockgrad::Gate::Beamsplitter { theta, phi, ma, mb }) }
    } else if tag == atoms::phaseshift() {
        let (_, phi, mode): (Atom, f64, usize) = op.decode()?;
        if !in_range(&[mode]) { Err("mode") } else { Ok(fockgrad::Gate::Phaseshift { phi, mode }) }
    } else if tag == atoms::kerr() {
        let (_, kappa, mode): (Atom, f64, usize) = op.decode()?;
        if !in_range(&[mode]) { Err("mode") } else { Ok(fockgrad::Gate::Kerr { kappa, mode }) }
    } else if tag == atoms::passive() {
        let (_, u, modes): (Atom, Term, Vec<usize>) = op.decode()?;
        match cmat(u) {
            Ok((uv, ur, uc)) if ur == uc && ur == modes.len() && modes_ok(&modes, n) => Ok(fockgrad::Gate::Passive { u: uv, modes }),
            _ => Err("U is k x k for k distinct modes"),
        }
    } else if tag == atoms::displacement() {
        let (_, r, phi, mode): (Atom, f64, f64, usize) = op.decode()?;
        if !in_range(&[mode]) { Err("mode") } else { Ok(fockgrad::Gate::Displacement { r, phi, mode }) }
    } else if tag == atoms::squeezing() {
        let (_, r, phi, mode): (Atom, f64, f64, usize) = op.decode()?;
        if !in_range(&[mode]) { Err("mode") } else { Ok(fockgrad::Gate::Squeezing { r, phi, mode }) }
    } else {
        return Err(rustler::Error::BadArg);
    })
}

fn decode_terms(terms: Vec<Term>, n: usize) -> NifResult<Result<Vec<fockgrad::Term>, &'static str>> {
    let mut ts = Vec::with_capacity(terms.len());
    for t in terms {
        let tag: Atom = rustler::types::tuple::get_tuple(t)?.first().ok_or(rustler::Error::BadArg)?.decode()?;
        if tag == atoms::probability() {
            let (_, weight, modes, pattern): (Atom, f64, Vec<usize>, Vec<u32>) = t.decode()?;
            if !modes_ok(&modes, n) || modes.len() != pattern.len() { return Ok(Err("modes and pattern")); }
            ts.push(fockgrad::Term::Probability { weight, modes, pattern });
        } else if tag == atoms::photons() {
            let (_, weight, modes): (Atom, f64, Vec<usize>) = t.decode()?;
            if !modes_ok(&modes, n) { return Ok(Err("modes")); }
            ts.push(fockgrad::Term::Photons { weight, modes });
        } else {
            return Err(rustler::Error::BadArg);
        }
    }
    Ok(Ok(ts))
}

/// fock_dm_adjoint_gradient(Amps, Channels, Terms, NModes, Cutoff) -> {TermValues, ChannelGradients}: the adjoint
/// on density matrices (fockgrad::adjoint_dm), from the pure input Amps; channels the gates of
/// fock_adjoint_gradient, {loss, Eta, M} (one gradient) and {thermal_loss, Eta, Nth, M} (none)
#[rustler::nif(schedule = "DirtyCpu")]
fn fock_dm_adjoint_gradient<'a>(env: Env<'a>, amps: Term<'a>, chans: Vec<Term<'a>>, terms: Vec<Term<'a>>, n: usize, c: usize) -> NifResult<Term<'a>> {
    let (v, b) = fock_args!(env, amps, n, c, [0usize]);
    let mut cs = Vec::with_capacity(chans.len());
    for op in chans {
        let tag: Atom = rustler::types::tuple::get_tuple(op)?.first().ok_or(rustler::Error::BadArg)?.decode()?;
        if tag == atoms::loss() {
            let (_, eta, m): (Atom, f64, usize) = op.decode()?;
            if m >= n || !(0.0..=1.0).contains(&eta) { return Ok(bad_shape(env, "mode or eta")); }
            cs.push(fockgrad::Channel::Loss { eta, mode: m });
        } else if tag == atoms::thermal_loss() {
            let (_, eta, nth, m): (Atom, f64, f64, usize) = op.decode()?;
            if m >= n || !(0.0..=1.0).contains(&eta) || nth.is_nan() || nth < 0.0 { return Ok(bad_shape(env, "mode, eta or nth")); }
            cs.push(fockgrad::Channel::Thermal { eta, nth, mode: m });
        } else {
            match decode_gate(op, n)? {
                Ok(g) => cs.push(fockgrad::Channel::Gate(g)),
                Err(m) => return Ok(bad_shape(env, m)),
            }
        }
    }
    let ts = match decode_terms(terms, n)? {
        Ok(t) => t,
        Err(m) => return Ok(bad_shape(env, m)),
    };
    Ok(match fockgrad::adjoint_dm(&b, &v, &cs, &ts) {
        Ok((values, grads)) => (atoms::ok(), (values, grads)).encode(env),
        Err(e) => fock_error(env, e),
    })
}

/// sym_poly_mul(Vars, ExpsA, CoefA, ExpsB, CoefB, L) -> {ok, Poly} | overflow | packing (the symbolic engine's plain
/// products, polymul.rs): a polynomial as its terms' exponents, one per variable of Vars (sorted atom keys), and their
/// coefficients times L, two integers (real, imaginary) per term; the product as pq_sym_poly's map, its
/// coefficients over L * L in lowest terms
#[rustler::nif(schedule = "DirtyCpu")]
fn sym_poly_mul<'a>(env: Env<'a>, vars: Vec<Term<'a>>, exps_a: Vec<i64>, coef_a: Vec<i128>, exps_b: Vec<i64>, coef_b: Vec<i128>, denom: i128) -> NifResult<Term<'a>> {
    let nvars = vars.len();
    let shape = |e: &Vec<i64>, c: &Vec<i128>| c.len().is_multiple_of(2) && e.len() == nvars * (c.len() / 2);
    if !shape(&exps_a, &coef_a) || !shape(&exps_b, &coef_b) || denom < 1 {
        return Err(rustler::Error::BadArg);
    }
    let a = polymul::Poly { exps: exps_a, coef: coef_a };
    let b = polymul::Poly { exps: exps_b, coef: coef_b };
    sym_poly_term(env, &vars, polymul::mul(nvars, &a, &b), denom)
}

/// sym_poly_pow(Vars, Exps, Coef, N, D) -> {ok, Poly} | overflow | packing: a polynomial as for sym_poly_mul, its
/// coefficients times L, to the power N; D = L^N, the coefficients of the result over D in lowest terms
#[rustler::nif(schedule = "DirtyCpu")]
fn sym_poly_pow<'a>(env: Env<'a>, vars: Vec<Term<'a>>, exps: Vec<i64>, coef: Vec<i128>, n: u32, denom: i128) -> NifResult<Term<'a>> {
    let nvars = vars.len();
    if !coef.len().is_multiple_of(2) || exps.len() != nvars * (coef.len() / 2) || denom < 1 {
        return Err(rustler::Error::BadArg);
    }
    let a = polymul::Poly { exps, coef };
    sym_poly_term(env, &vars, polymul::pow(nvars, &a, n), denom)
}

/// a kernel result as pq_sym_poly's map, or the atom of its refusal
fn sym_poly_term<'a>(env: Env<'a>, vars: &[Term<'a>], r: Result<polymul::Poly, polymul::Refused>, denom: i128) -> NifResult<Term<'a>> {
    match r {
        Ok(p) => Ok((atoms::ok(), poly_map(env, vars, &p, denom)?).encode(env)),
        Err(e) => Ok(refused(env, e)),
    }
}

fn refused(env: Env, e: polymul::Refused) -> Term {
    match e {
        polymul::Refused::Overflow => atoms::overflow().encode(env),
        polymul::Refused::Packing => atoms::packing().encode(env),
    }
}

/// n / denom in lowest terms with a positive denominator, as pq_sym_exact:rat/2 makes it
fn rat_parts(n: i128, denom: i128) -> (i128, i128) {
    let g = polymul::gcd(n.unsigned_abs(), denom as u128) as i128;
    (n / g, denom / g)
}

/// A variable of the kernel: an atom key of a monomial's atom list, or {expi, X}, the exponential factor
/// exp(k i X) of the monomial's exponential list (Base the monomial X, Sym the term {sym, X}).
enum VarKind<'a> {
    Atom(Term<'a>),
    Exp { base: Term<'a>, sym: Term<'a> },
}

fn var_kinds<'a>(env: Env<'a>, vars: &[Term<'a>]) -> NifResult<Vec<VarKind<'a>>> {
    let nil: Term<'a> = Vec::<Term<'a>>::new().encode(env);
    vars.iter()
        .map(|&v| {
            if let Ok(t) = rustler::types::tuple::get_tuple(v) {
                if t.len() == 2 && t[0].decode::<Atom>().is_ok_and(|a| a == atoms::expi()) {
                    let sym = (atoms::sym(), t[1]).encode(env);
                    let base = rustler::types::tuple::make_tuple(env, &[vec![(sym, (1i64, 1i64)).encode(env)].encode(env), nil]);
                    return Ok(VarKind::Exp { base, sym });
                }
            }
            Ok(VarKind::Atom(v))
        })
        .collect()
}

/// terms as pq_sym_poly's map: monomials {Atoms, Exponentials} from Vars ({V, {E, 1}} for an atom key, {Base,
/// {q, {0, 1}, {E, 1}}} for {expi, X}), coefficients over Denom in lowest terms
fn poly_map<'a>(env: Env<'a>, vars: &[Term<'a>], p: &polymul::Poly, denom: i128) -> NifResult<Term<'a>> {
    let nvars = vars.len();
    let kinds = var_kinds(env, vars)?;
    let q = atoms::q().encode(env);
    let zero = (0i64, 1i64).encode(env);
    let mut factor_terms: HashMap<(usize, i64), Term<'a>> = HashMap::new();
    let n = p.coef.len() / 2;
    let mut keys = Vec::with_capacity(n);
    let mut values = Vec::with_capacity(n);
    for t in 0..n {
        let mut alg = Vec::with_capacity(nvars);
        let mut exp = Vec::new();
        for (j, kind) in kinds.iter().enumerate() {
            let e = p.exps[t * nvars + j];
            if e != 0 {
                let f = *factor_terms.entry((j, e)).or_insert_with(|| match kind {
                    VarKind::Atom(v) => (*v, (e, 1i64)).encode(env),
                    VarKind::Exp { base, .. } => (*base, rustler::types::tuple::make_tuple(env, &[q, zero, (e, 1i64).encode(env)])).encode(env),
                });
                match kind {
                    VarKind::Atom(_) => alg.push(f),
                    VarKind::Exp { .. } => exp.push(f),
                }
            }
        }
        keys.push(rustler::types::tuple::make_tuple(env, &[alg.encode(env), exp.encode(env)]));
        values.push(rustler::types::tuple::make_tuple(
            env,
            &[q, rat_parts(p.coef[2 * t], denom).encode(env), rat_parts(p.coef[2 * t + 1], denom).encode(env)],
        ));
    }
    Term::map_from_term_arrays(env, &keys, &values)
}

/// A polynomial kept in Rust (rpoly.rs; pq_sym_rpoly holds its variables).
pub struct RPolyRes(rpoly::RPoly);

#[rustler::resource_impl]
impl rustler::Resource for RPolyRes {}

fn rpoly_result<'a>(env: Env<'a>, r: Result<rpoly::RPoly, polymul::Refused>) -> Term<'a> {
    match r {
        Ok(p) => (atoms::ok(), ResourceArc::new(RPolyRes(p))).encode(env),
        Err(e) => refused(env, e),
    }
}

/// rpoly_new(NVars, Exps, Coef, Denom) -> Resource: terms as for sym_poly_mul, their coefficients over Denom
#[rustler::nif(schedule = "DirtyCpu")]
fn rpoly_new(nvars: usize, exps: Vec<i64>, coef: Vec<i128>, denom: i128) -> NifResult<ResourceArc<RPolyRes>> {
    if !coef.len().is_multiple_of(2) || exps.len() != nvars * (coef.len() / 2) || denom < 1 {
        return Err(rustler::Error::BadArg);
    }
    Ok(ResourceArc::new(RPolyRes(rpoly::RPoly::new(nvars, polymul::Poly { exps, coef }, denom))))
}

fn maps_ok(a: &rpoly::RPoly, ma: &[usize], b: &rpoly::RPoly, mb: &[usize], n: usize) -> bool {
    ma.len() == a.nvars && mb.len() == b.nvars && ma.iter().chain(mb).all(|&j| j < n)
}

/// rpoly_mul(A, MapA, B, MapB, N) -> {ok, Resource} | overflow | packing: A's variable j is the result's MapA[j]
#[rustler::nif(schedule = "DirtyCpu")]
fn rpoly_mul<'a>(env: Env<'a>, a: ResourceArc<RPolyRes>, ma: Vec<usize>, b: ResourceArc<RPolyRes>, mb: Vec<usize>, n: usize) -> NifResult<Term<'a>> {
    if !maps_ok(&a.0, &ma, &b.0, &mb, n) {
        return Err(rustler::Error::BadArg);
    }
    Ok(rpoly_result(env, rpoly::mul(&a.0, &ma, &b.0, &mb, n)))
}

/// rpoly_add(A, MapA, B, MapB, N) -> {ok, Resource} | overflow | packing
#[rustler::nif(schedule = "DirtyCpu")]
fn rpoly_add<'a>(env: Env<'a>, a: ResourceArc<RPolyRes>, ma: Vec<usize>, b: ResourceArc<RPolyRes>, mb: Vec<usize>, n: usize) -> NifResult<Term<'a>> {
    if !maps_ok(&a.0, &ma, &b.0, &mb, n) {
        return Err(rustler::Error::BadArg);
    }
    Ok(rpoly_result(env, rpoly::add(&a.0, &ma, &b.0, &mb, n)))
}

/// rpoly_pow(A, K) -> {ok, Resource} | overflow | packing
#[rustler::nif(schedule = "DirtyCpu")]
fn rpoly_pow(env: Env, a: ResourceArc<RPolyRes>, k: u32) -> Term {
    rpoly_result(env, rpoly::pow(&a.0, k))
}

/// rpoly_permanent(NVars, K, Entries) -> {ok, Resource} | overflow | packing: the permanent of a K x K matrix of
/// polynomials with integer coefficients over NVars variables, its entries row-major as {Exps, Coef} (as for
/// rpoly_new, denominator 1), by the subset expansion (polymul::permanent)
#[rustler::nif(schedule = "DirtyCpu")]
fn rpoly_permanent(env: Env, nvars: usize, k: usize, entries: Vec<(Vec<i64>, Vec<i128>)>) -> NifResult<Term> {
    let mut ps = Vec::with_capacity(entries.len());
    for (exps, coef) in entries {
        if !coef.len().is_multiple_of(2) || exps.len() != nvars * (coef.len() / 2) {
            return Err(rustler::Error::BadArg);
        }
        ps.push(polymul::Poly { exps, coef });
    }
    Ok(rpoly_result(env, polymul::permanent(nvars, k, &ps).map(|p| rpoly::RPoly::new(nvars, p, 1))))
}

/// mgcd_mod(P, NVars, A, B) -> {ok, Terms} | failed: the monic gcd modulo the prime P of two polynomials given as
/// [{Exps, Coef}] (exponents per variable, coefficients in [0, P)), its terms in descending lexicographic order of
/// the exponents (mgcd.rs; decision record SY2)
#[rustler::nif(schedule = "DirtyCpu")]
fn mgcd_mod(env: Env, p: u64, nvars: usize, a: Vec<(Vec<u32>, u64)>, b: Vec<(Vec<u32>, u64)>) -> NifResult<Term> {
    if !(3..1 << 63).contains(&p) || a.iter().chain(&b).any(|(e, _)| e.len() != nvars) {
        return Err(rustler::Error::BadArg);
    }
    Ok(guarded(env, || match mgcd::gcd_terms(nvars, a, b, p) {
        Some(g) => (atoms::ok(), g.terms).encode(env),
        None => atoms::failed().encode(env),
    }))
}

/// mfactor_lift(P, NVars, F, Pts, Us, Lc) -> {ok, [Terms]} | failed: Wang's multivariate Hensel lifting modulo the
/// prime P of F = prod U_i, the U_i given at x_j = Pts (j = 2..NVars) as dense univariate polynomials, every U_i's
/// leading coefficient in x1 forced to Lc (mfactor.rs; decision record SY2)
#[rustler::nif(schedule = "DirtyCpu")]
fn mfactor_lift(env: Env, p: u64, nvars: usize, f: Vec<(Vec<u32>, u64)>, pts: Vec<u64>, us: Vec<Vec<u64>>, lc: Vec<(Vec<u32>, u64)>) -> NifResult<Term> {
    if !(3..1 << 63).contains(&p) || pts.len() + 1 != nvars || f.iter().chain(&lc).any(|(e, _)| e.len() != nvars) || us.len() < 2 {
        return Err(rustler::Error::BadArg);
    }
    Ok(guarded(env, || match mfactor::lift(p, nvars, f, pts, us, lc) {
        Some(fs) => (atoms::ok(), fs).encode(env),
        None => atoms::failed().encode(env),
    }))
}

/// factor_mod(P, F, CountOnly) -> {Count, Factors}: the monic irreducible factors of a monic square-free F
/// (dense, the constant first) modulo the odd prime P (mfactor.rs)
#[rustler::nif(schedule = "DirtyCpu")]
fn factor_mod(p: u64, f: Vec<u64>, count_only: bool) -> NifResult<(usize, Vec<Vec<u64>>)> {
    if !(3..1 << 63).contains(&p) || p.is_multiple_of(2) || f.len() < 2 || f.last() != Some(&1) {
        return Err(rustler::Error::BadArg);
    }
    Ok(mfactor::factor_mod(p, f, count_only))
}

/// rpoly_scale(A, Re, Im, Den) -> {ok, Resource} | overflow: A times (Re + i Im) / Den
#[rustler::nif(schedule = "DirtyCpu")]
fn rpoly_scale(env: Env, a: ResourceArc<RPolyRes>, re: i128, im: i128, den: i128) -> NifResult<Term> {
    if den < 1 {
        return Err(rustler::Error::BadArg);
    }
    Ok(rpoly_result(env, rpoly::scale(&a.0, re, im, den)))
}

/// rpoly_info(A) -> {Terms, NVars}
#[rustler::nif]
fn rpoly_info(a: ResourceArc<RPolyRes>) -> (usize, usize) {
    (a.0.len(), a.0.nvars)
}

/// rpoly_to_map(A, Vars) -> pq_sym_poly's map
#[rustler::nif(schedule = "DirtyCpu")]
fn rpoly_to_map<'a>(env: Env<'a>, a: ResourceArc<RPolyRes>, vars: Vec<Term<'a>>) -> NifResult<Term<'a>> {
    if vars.len() != a.0.nvars {
        return Err(rustler::Error::BadArg);
    }
    poly_map(env, &vars, &a.0.p, a.0.denom)
}

/// rpoly_to_ast(A, Vars) -> pq_sym_norm:to_ast/1's result, for variables that are all {sym, X} or {expi, X}: the
/// terms in print order, a term {mul, [Coeff | Factors]} (a constant just its coefficient), the factors {sym, X} or
/// {pow, {sym, X}, E} and then {exp, {mul, [{complex, 0, K}, {sym, X}]}}, a coefficient N, {rat, N, D} or
/// {complex, Re, Im}; no term 0, one term itself, more {add, Terms}
#[rustler::nif(schedule = "DirtyCpu")]
fn rpoly_to_ast<'a>(env: Env<'a>, a: ResourceArc<RPolyRes>, vars: Vec<Term<'a>>) -> NifResult<Term<'a>> {
    let r = &a.0;
    if vars.len() != r.nvars {
        return Err(rustler::Error::BadArg);
    }
    let kinds = var_kinds(env, &vars)?;
    let is_exp: Vec<bool> = kinds.iter().map(|k| matches!(k, VarKind::Exp { .. })).collect();
    let rat_ast = |x: i128| -> Term<'a> {
        if r.denom == 1 {
            return x.encode(env);
        }
        let (n, d) = rat_parts(x, r.denom);
        if d == 1 { n.encode(env) } else { (atoms::rat(), n, d).encode(env) }
    };
    let (mul, pow) = (atoms::mul().encode(env), atoms::pow().encode(env));
    // each variable's factor terms, built once per exponent: a table over the variable's exponent range
    let n = r.nvars;
    let lo: Vec<i64> = (0..n).map(|j| (0..r.len()).map(|t| r.p.exps[t * n + j]).min().unwrap_or(0)).collect();
    let hi: Vec<i64> = (0..n).map(|j| (0..r.len()).map(|t| r.p.exps[t * n + j]).max().unwrap_or(0)).collect();
    let mut factor_terms: Vec<Vec<Option<Term<'a>>>> = (0..n).map(|j| vec![None; (hi[j] - lo[j] + 1) as usize]).collect();
    let mut factor = |j: usize, e: i64| -> Term<'a> {
        *factor_terms[j][(e - lo[j]) as usize].get_or_insert_with(|| match &kinds[j] {
            VarKind::Atom(v) if e == 1 => *v,
            VarKind::Atom(v) => rustler::types::tuple::make_tuple(env, &[pow, *v, e.encode(env)]),
            VarKind::Exp { sym, .. } => {
                let arg = rustler::types::tuple::make_tuple(env, &[mul, vec![(atoms::complex(), 0i64, e).encode(env), *sym].encode(env)]);
                (atoms::exp(), arg).encode(env)
            }
        })
    };
    let mut out = Vec::with_capacity(r.len());
    let mut fs: Vec<Term<'a>> = Vec::with_capacity(n + 1);
    for t in rpoly::print_order(r, &is_exp) {
        let (re, im) = (r.p.coef[2 * t], r.p.coef[2 * t + 1]);
        let c = if im == 0 { rat_ast(re) } else { (atoms::complex(), rat_ast(re), rat_ast(im)).encode(env) };
        fs.clear();
        fs.push(c);
        // the atoms first, then the exponentials, each in variable order
        for pass_exp in [false, true] {
            for (j, &ex) in is_exp.iter().enumerate() {
                let e = r.p.exps[t * n + j];
                if e != 0 && ex == pass_exp {
                    fs.push(factor(j, e));
                }
            }
        }
        out.push(if fs.len() == 1 { c } else { rustler::types::tuple::make_tuple(env, &[mul, fs.encode(env)]) });
    }
    Ok(match out.len() {
        0 => 0.encode(env),
        1 => out[0],
        _ => (atoms::add(), out).encode(env),
    })
}

/// rpoly_nodes(A, Weights) -> the node count (pq_symbolic:size/1) of rpoly_to_ast(A, Vars)'s result, without
/// building it, so a result over max_expr_nodes is refused before it is made. Weights: per variable {false, W}
/// for an atom key V (W = size(V)) or {true, W} for {expi, X} (W = size({sym, X})). Mirrors rpoly_to_ast: a tuple
/// counts 1 plus its elements after the tag, a list its elements, a number or atom 1.
#[rustler::nif(schedule = "DirtyCpu")]
fn rpoly_nodes(a: ResourceArc<RPolyRes>, weights: Vec<(bool, u64)>) -> NifResult<u64> {
    let r = &a.0;
    if weights.len() != r.nvars {
        return Err(rustler::Error::BadArg);
    }
    let n = r.nvars;
    let rat = |x: i128| -> u64 {
        if r.denom == 1 || rat_parts(x, r.denom).1 == 1 { 1 } else { 3 }
    };
    let mut terms = 0u64;
    for t in 0..r.len() {
        let (re, im) = (r.p.coef[2 * t], r.p.coef[2 * t + 1]);
        let c = if im == 0 { rat(re) } else { 1 + rat(re) + rat(im) };
        let mut fs = 0u64;
        let mut any = false;
        for (j, &(is_exp, w)) in weights.iter().enumerate() {
            let e = r.p.exps[t * n + j];
            if e == 0 {
                continue;
            }
            any = true;
            fs += match (is_exp, e) {
                (false, 1) => w,                 // V
                (false, _) => 2 + w,             // {pow, V, E}
                (true, _) => 5 + w,              // {exp, {mul, [{complex, 0, E}, Sym]}}
            };
        }
        terms += if any { 1 + c + fs } else { c }; // {mul, [C | Factors]} or C
    }
    Ok(match r.len() {
        0 => 1,
        1 => terms,
        _ => 1 + terms, // {add, Terms}
    })
}

/// Polynomials prepared for counting their Horner operations (hcount.rs; H4).
pub struct HornerRes(hcount::Prepared);

#[rustler::resource_impl]
impl rustler::Resource for HornerRes {}

/// horner_prepare(NVars, Polys) -> {ok, Resource} | packing | overflow: plain polynomials of symbols ({Exps, Coef,
/// Den} each, as for sym_poly_mul, over the same variables), packed once for horner_count/2
#[rustler::nif(schedule = "DirtyCpu")]
fn horner_prepare<'a>(env: Env<'a>, nvars: usize, polys: Vec<(Vec<i64>, Vec<i128>, i128)>) -> NifResult<Term<'a>> {
    let mut ps = Vec::with_capacity(polys.len());
    for (exps, coef, den) in polys {
        if !coef.len().is_multiple_of(2) || exps.len() != nvars * (coef.len() / 2) || den < 1 {
            return Err(rustler::Error::BadArg);
        }
        ps.push((polymul::Poly { exps, coef }, den));
    }
    Ok(match hcount::prepare(nvars, &ps) {
        Ok(p) => (atoms::ok(), ResourceArc::new(HornerRes(p))).encode(env),
        Err(e) => refused(env, e),
    })
}

/// horner_count(Resource, Order) -> {ok, Ops} | overflow: the operations of pq_sym_slp's Horner programs of the
/// prepared polynomials for the variable order Order (variable indices, first to last), without building them
#[rustler::nif(schedule = "DirtyCpu")]
fn horner_count<'a>(env: Env<'a>, prep: ResourceArc<HornerRes>, order: Vec<usize>) -> NifResult<Term<'a>> {
    if order.iter().any(|&j| j >= prep.0.nvars_of()) {
        return Err(rustler::Error::BadArg);
    }
    Ok(match hcount::count(&prep.0, &order) {
        Ok(n) => (atoms::ok(), n).encode(env),
        Err(e) => refused(env, e),
    })
}

/// A straight-line program prepared for evaluation over prime fields (ffslp.rs; R1), with the cache its linear-system
/// black boxes share.
pub struct FfRes(ffslp::BlackBox, ffslp::LinCache, ffslp::Plans);

#[rustler::resource_impl]
impl rustler::Resource for FfRes {}

/// ff_prepare(NInputs, Ops, Outputs) -> {ok, Resource} | {error, bad_shape}: Ops in slot order, each {input, I} |
/// {const, Sign, NumLimbs, DenLimbs} (64-bit limbs, least significant first) | {mul, A, B} | {add, A, B} | {sub, A, B} | {pow, A, E} (A, B earlier slots; E an integer)
#[rustler::nif(schedule = "DirtyCpu")]
fn ff_prepare<'a>(env: Env<'a>, ninputs: usize, ops: Vec<Term<'a>>, outputs: Vec<usize>) -> NifResult<Term<'a>> {
    let mut prog = Vec::with_capacity(ops.len());
    for op in ops {
        let t = rustler::types::tuple::get_tuple(op)?;
        let tag: Atom = t.first().ok_or(rustler::Error::BadArg)?.decode()?;
        let arg = |i: usize| -> NifResult<Term<'a>> { t.get(i).copied().ok_or(rustler::Error::BadArg) };
        prog.push(if tag == atoms::input() {
            ffslp::Op::Input(arg(1)?.decode()?)
        } else if tag == atoms::const_() {
            ffslp::Op::Const(arg(1)?.decode()?, arg(2)?.decode()?, arg(3)?.decode()?)
        } else if tag == atoms::mul() {
            ffslp::Op::Mul(arg(1)?.decode()?, arg(2)?.decode()?)
        } else if tag == atoms::add() {
            ffslp::Op::Add(arg(1)?.decode()?, arg(2)?.decode()?)
        } else if tag == atoms::sub() {
            ffslp::Op::Sub(arg(1)?.decode()?, arg(2)?.decode()?)
        } else if tag == atoms::pow() {
            ffslp::Op::Pow(arg(1)?.decode()?, arg(2)?.decode()?)
        } else {
            return Ok(bad_shape(env, "ff op"));
        });
    }
    let p = ffslp::Program { ops: prog, outputs, ninputs };
    Ok(match p.check() {
        Ok(()) => (atoms::ok(), ResourceArc::new(FfRes(ffslp::BlackBox::Prog(p), ffslp::LinCache::default(), ffslp::Plans::default()))).encode(env),
        Err(_) => bad_shape(env, "ff program"),
    })
}

/// ff_eval(Resource, P, Points) -> {ok, Values} | bad_prime: the outputs mod the prime P (< 2^63) at every point
/// (Points: NInputs residues per point, flat), output by output and point by point, flat; a point where the
/// program divides by zero has every output 18446744073709551615
#[rustler::nif(schedule = "DirtyCpu")]
fn ff_eval<'a>(env: Env<'a>, prog: ResourceArc<FfRes>, p: u64, points: Vec<u64>) -> NifResult<Term<'a>> {
    if !(3..(1u64 << 63)).contains(&p) {
        return Err(rustler::Error::BadArg);
    }
    let r = match &prog.0 {
        ffslp::BlackBox::Prog(pr) => pr.eval(p, &points),
        bb => bb.eval1(p, &points),
    };
    Ok(match r {
        Ok(v) => (atoms::ok(), v).encode(env),
        Err(ffslp::FfError::BadPrime) => atoms::bad_prime().encode(env),
        Err(ffslp::FfError::Shape) => bad_shape(env, "ff points"),
    })
}

/// ff_tvandermonde(P, Nodes, Values) -> {ok, Coefficients} | singular: the c with Values[i] = sum_j c_j Nodes_j^i
/// (i from 0) mod the prime P, for distinct nodes (Zippel's interpolation, R1)
#[rustler::nif(schedule = "DirtyCpu")]
fn ff_tvandermonde<'a>(env: Env<'a>, p: u64, nodes: Vec<u64>, values: Vec<u64>) -> NifResult<Term<'a>> {
    if !(3..(1u64 << 63)).contains(&p) || nodes.len() != values.len() {
        return Err(rustler::Error::BadArg);
    }
    Ok(match ffslp::tvandermonde(p, &nodes, &values) {
        Some(c) => (atoms::ok(), c).encode(env),
        None => atoms::singular().encode(env),
    })
}

/// ff_column(Resource, P, R, N, Support, Suffix) -> {ok, Coefficients} | bad | singular | bad_prime: one column of
/// Zippel's interpolation (ffslp.rs; R1): the coefficients of the N monomials of Support (exponent rows of
/// length(R), flat) in the program's first output at the points (R^i, Suffix), i = 1 .. N
#[rustler::nif(schedule = "DirtyCpu")]
fn ff_column<'a>(env: Env<'a>, prog: ResourceArc<FfRes>, p: u64, r: Vec<u64>, n: usize, support: Vec<u32>, suffix: Vec<u64>) -> NifResult<Term<'a>> {
    if !(3..(1u64 << 63)).contains(&p) {
        return Err(rustler::Error::BadArg);
    }
    Ok(match prog.0.column(p, &r, n, &support, &suffix) {
        Ok(c) => (atoms::ok(), c).encode(env),
        Err(ffslp::ColumnError::Bad) => atoms::bad().encode(env),
        Err(ffslp::ColumnError::Singular) => atoms::singular().encode(env),
        Err(ffslp::ColumnError::BadPrime) => atoms::bad_prime().encode(env),
        Err(ffslp::ColumnError::Shape) => bad_shape(env, "ff column"),
    })
}

/// ff_line_column(Resource, P, Shift, R, N, Support, Suffix, Ts, Dn, Dd) -> {ok, [Coefficients]} | bad | singular |
/// bad_prime: one column of the multi-output Zippel interpolation of a rational function's coefficients along lines
/// (ffslp.rs; R1 phase 4): Dn + Dd + 1 rows (n_0 .. n_Dn, d_1 .. d_Dd) of N values each
#[rustler::nif(schedule = "DirtyCpu")]
#[allow(clippy::too_many_arguments)]
fn ff_line_column<'a>(env: Env<'a>, prog: ResourceArc<FfRes>, p: u64, shift: Vec<u64>, r: Vec<u64>, n: usize, support: Vec<u32>,
                      suffix: Vec<u64>, ts: Vec<u64>, dn: usize, dd: usize) -> NifResult<Term<'a>> {
    if !(3..(1u64 << 63)).contains(&p) {
        return Err(rustler::Error::BadArg);
    }
    Ok(match prog.0.line_column(p, &shift, &r, n, &support, &suffix, &ts, dn, dd) {
        Ok(c) => (atoms::ok(), c).encode(env),
        Err(ffslp::ColumnError::Bad) => atoms::bad().encode(env),
        Err(ffslp::ColumnError::Singular) => atoms::singular().encode(env),
        Err(ffslp::ColumnError::BadPrime) => atoms::bad_prime().encode(env),
        Err(ffslp::ColumnError::Shape) => bad_shape(env, "ff line column"),
    })
}

/// ff_linsys(Resource, N, M, Want, Col, Pattern, BPattern, Scale) -> {ok, Resource} | {error, bad_shape}: the black
/// box solving A u = B at each point, A and B sparse: row r of A holds the columns Pattern[r] (increasing, < N), row r
/// of B the right-hand sides BPattern[r] (increasing, < M); the program's outputs are A's entries row by row, then
/// B's; its value u[Want] for right-hand side Col, times the product of Scale's linear factors ({Coefficients per
/// input, Constant, Power}; [] for none) (ffslp.rs; R1 phase 5)
#[rustler::nif]
#[allow(clippy::too_many_arguments)]
fn ff_linsys<'a>(env: Env<'a>, prog: ResourceArc<FfRes>, n: usize, m: usize, want: usize, col: usize, pattern: Vec<Vec<u32>>,
                 bpattern: Vec<Vec<u32>>, scale: Vec<(Vec<i64>, i64, u32)>) -> NifResult<Term<'a>> {
    let nnz: usize = pattern.iter().chain(&bpattern).map(Vec::len).sum();
    let ok = |pat: &Vec<Vec<u32>>, lim: usize| pat.len() == n && pat.iter().all(|r| r.windows(2).all(|w| w[0] < w[1]) && r.iter().all(|&c| (c as usize) < lim));
    Ok(match &prog.0 {
        ffslp::BlackBox::Prog(pr) if ok(&pattern, n) && ok(&bpattern, m) && pr.outputs.len() == nnz && want < n && col < m && n > 0
            && scale.iter().all(|f| f.0.len() == pr.ninputs) => {
            let pattern = std::sync::Arc::new((pattern, bpattern));
            let cache = prog.1.clone();
            let scale = std::sync::Arc::new(scale);
            // the system's learned elimination, shared with its other black boxes
            let plan = match prog.2.lock() {
                Ok(mut plans) => plans.entry((n, m, want)).or_default().clone(),
                Err(_) => ffslp::PlanSlot::default(),
            };
            (atoms::ok(), ResourceArc::new(FfRes(ffslp::BlackBox::Lin { prog: pr.clone(), n, m, want, col, pattern, cache: cache.clone(), scale, plan }, cache, prog.2.clone()))).encode(env)
        }
        _ => bad_shape(env, "linear system: n rows of increasing columns < n and right-hand sides < m, one output per entry, a scale factor per input"),
    })
}

/// ff_linsys_all(Resource, P, Points) -> {ok, [Values | bad]}: per point, u[Want] for every right-hand side
#[rustler::nif(schedule = "DirtyCpu")]
fn ff_linsys_all<'a>(env: Env<'a>, prog: ResourceArc<FfRes>, p: u64, points: Vec<u64>) -> NifResult<Term<'a>> {
    if !(3..(1u64 << 63)).contains(&p) {
        return Err(rustler::Error::BadArg);
    }
    Ok(match prog.0.eval_all(p, &points) {
        Ok(rows) => {
            let out: Vec<Term<'a>> = rows.into_iter().map(|r| match r { Some(v) => v.encode(env), None => atoms::bad().encode(env) }).collect();
            (atoms::ok(), out).encode(env)
        }
        Err(_) => bad_shape(env, "ff linsys points"),
    })
}

/// ff_pivots(P, Rows, N, Targets) -> {PivotRows, PivotColumns, Needed}: the pivots of a sparse matrix mod P (Rows:
/// lists of {Column, Value}, increasing columns < N), by elimination in column order, and the rows the Targets
/// (columns) need, by mark and sweep (ffslp.rs; R1 phase 5)
#[rustler::nif(schedule = "DirtyCpu")]
fn ff_pivots(p: u64, rows: Vec<Vec<(usize, u64)>>, n: usize, targets: Vec<usize>) -> NifResult<(Vec<usize>, Vec<usize>, Vec<usize>)> {
    let sorted = rows.iter().all(|r| r.windows(2).all(|w| w[0].0 < w[1].0) && r.iter().all(|e| e.0 < n));
    if !(3..(1u64 << 63)).contains(&p) || !sorted {
        return Err(rustler::Error::BadArg);
    }
    Ok(ffslp::pivots(p, rows, n, &targets))
}

/// ee_hard_sum(Process, Parameters, Lattice, N) -> {ok, {Sums, Lattice1}}: N points of pq_ee_hard's Monte Carlo loop from a lattice
/// state on (eehard.rs). Process 0..8 = pair, bhabha, moller, higgs_z, z_z, gamma_z, gamma_gamma, exchange, anti_exchange; Parameters = [sqrt(s), alpha, mZ, mH,
/// GammaZ, me, mf, gL, gR, sin^2 thetaW, omega, cos_max]
#[rustler::nif(schedule = "DirtyCpu")]
fn ee_hard_sum<'a>(env: Env<'a>, process: u8, v: Vec<f64>, lattice: Vec<f64>, n: u64) -> NifResult<Term<'a>> {
    use eehard::Proc::*;
    let proc = *[Pair, Bhabha, Moller, HiggsZ, ZZ, GammaZ, GammaGamma, Exchange, AntiExchange].get(process as usize).ok_or(rustler::Error::BadArg)?;
    let mut x: [f64; 5] = lattice.try_into().map_err(|_| rustler::Error::BadArg)?;
    let [rs, alpha, mz, mh, gz, me, mf, gl, gr, sw2, omega, cos_max]: [f64; 12] = v.try_into().map_err(|_| rustler::Error::BadArg)?;
    if n > 10_000_000 || !x.iter().all(|y| (0.0..1.0).contains(y)) {
        return Err(rustler::Error::BadArg);
    }
    let p = eehard::Par { proc, rs, alpha, mz, mh, gz, me, mf, gl, gr, sw2, omega, cos_max };
    Ok(guarded(env, || {
        let s = eehard::sum(&p, &mut x, n);
        if s.iter().all(|y| y.is_finite()) { (atoms::ok(), (s.to_vec(), x.to_vec())).encode(env) } else { error(env, atoms::non_finite()) }
    }))
}

/// ee_sabs_sum([sqrt(s), alpha, m, omega, theta1, theta2, lower, upper], [{Kind, Z, Theta0}], Lattice, N) -> {ok, {Sums, Lattice1}}: N points of
/// pq_ee_sabs's Monte Carlo loop (sabs.rs)
#[rustler::nif(schedule = "DirtyCpu")]
fn ee_sabs_sum<'a>(env: Env<'a>, v: Vec<f64>, sel: Vec<(u8, f64, f64)>, lattice: Vec<f64>, n: u64) -> NifResult<Term<'a>> {
    let p = sabs::Par(v.try_into().map_err(|_| rustler::Error::BadArg)?);
    let mut x: [f64; 5] = lattice.try_into().map_err(|_| rustler::Error::BadArg)?;
    if n > 10_000_000 || !x.iter().all(|y| (0.0..1.0).contains(y)) || sel.iter().any(|s| s.0 > 3) {
        return Err(rustler::Error::BadArg);
    }
    Ok(guarded(env, || {
        let s = sabs::sum(&p, &sel, &mut x, n);
        if s.iter().all(|y| y.is_finite()) { (atoms::ok(), (s, x.to_vec())).encode(env) } else { error(env, atoms::non_finite()) }
    }))
}

/// qq_prompt_sum([sqrt(s), alpha, alpha_s, charge, mass, omega, cos_max, Mgg], Lattice, N) -> {ok, {Sums, Lattice1}}: N points of
/// pq_qq_prompt's Monte Carlo loop (prompt.rs)
#[rustler::nif(schedule = "DirtyCpu")]
fn qq_prompt_sum<'a>(env: Env<'a>, v: Vec<f64>, lattice: Vec<f64>, n: u64) -> NifResult<Term<'a>> {
    let p = prompt::Par(v.try_into().map_err(|_| rustler::Error::BadArg)?);
    let mut x: [f64; 5] = lattice.try_into().map_err(|_| rustler::Error::BadArg)?;
    if n > 10_000_000 || !x.iter().all(|y| (0.0..1.0).contains(y)) {
        return Err(rustler::Error::BadArg);
    }
    Ok(guarded(env, || {
        let s = prompt::sum(&p, &mut x, n);
        if s.iter().all(|y| y.is_finite()) { (atoms::ok(), (s.to_vec(), x.to_vec())).encode(env) } else { error(env, atoms::non_finite()) }
    }))
}

/// top_gluon_sum({kind, heavy, compound}, [sqrt(s), mt, mb, mu, md, Gt, MW, GW, C, cut], Lattice, N) -> {ok, {Sum, Lattice1}}: N points
/// of pq_top_gluon's Monte Carlo loop (topline.rs)
#[rustler::nif(schedule = "DirtyCpu")]
fn top_gluon_sum<'a>(env: Env<'a>, kind: (i64, bool, bool), v: Vec<f64>, lattice: Vec<f64>, n: u64) -> NifResult<Term<'a>> {
    let v: [f64; 10] = v.try_into().map_err(|_| rustler::Error::BadArg)?;
    let p = topline::Par { kind: kind.0, heavy: kind.1, compound: kind.2, rs: v[0], m: [v[1], v[2], v[3], v[4]], gt: v[5], mw: v[6], gw: v[7], c: v[8], cut: v[9], charges: None, real_products: false };
    let mut x: [f64; 5] = lattice.try_into().map_err(|_| rustler::Error::BadArg)?;
    if n > 10_000_000 || !x.iter().all(|y| (0.0..1.0).contains(y)) {
        return Err(rustler::Error::BadArg);
    }
    Ok(guarded(env, || {
        let s = topline::sum(&p, &mut x, n);
        if s.is_finite() { (atoms::ok(), (s, x.to_vec())).encode(env) } else { error(env, atoms::non_finite()) }
    }))
}

/// top_photon_sum({kind, heavy}, [sqrt(s), mt, mb, mu, md, Gt, MW, GW, C, cut, Qt, Qb, Qu, Qd], Lattice, N) -> {ok, {Sum, Lattice1}}: N points
/// of the loop with a photon (topline.rs) for the decay (kind 4: with real_products) or production, heavy: the variables for a photon of the top quark's line
#[rustler::nif(schedule = "DirtyCpu")]
fn top_photon_sum<'a>(env: Env<'a>, kind: (i64, bool), v: Vec<f64>, lattice: Vec<f64>, n: u64) -> NifResult<Term<'a>> {
    let v: [f64; 14] = v.try_into().map_err(|_| rustler::Error::BadArg)?;
    let p = topline::Par { kind: kind.0 % 4, heavy: kind.1, compound: false, rs: v[0], m: [v[1], v[2], v[3], v[4]], gt: v[5], mw: v[6], gw: v[7], c: v[8], cut: v[9], charges: Some([v[10], v[11], v[12], v[13]]), real_products: kind.0 == 4 };
    let mut x: [f64; 5] = lattice.try_into().map_err(|_| rustler::Error::BadArg)?;
    if n > 10_000_000 || !x.iter().all(|y| (0.0..1.0).contains(y)) {
        return Err(rustler::Error::BadArg);
    }
    Ok(guarded(env, || {
        let s = topline::sum(&p, &mut x, n);
        if s.is_finite() { (atoms::ok(), (s, x.to_vec())).encode(env) } else { error(env, atoms::non_finite()) }
    }))
}

/// top_from_gluon_sum(Kind, [sqrt(s), mt, mq, MW, C], Lattice, N) -> {ok, {Sum, Lattice1}}: N points of the loop with an incoming gluon of pq_top_hadron (gt.rs)
#[rustler::nif(schedule = "DirtyCpu")]
fn top_from_gluon_sum<'a>(env: Env<'a>, kind: i64, v: Vec<f64>, lattice: Vec<f64>, n: u64) -> NifResult<Term<'a>> {
    let [rs, mt, mq, mw, c]: [f64; 5] = v.try_into().map_err(|_| rustler::Error::BadArg)?;
    let mut x: [f64; 4] = lattice.try_into().map_err(|_| rustler::Error::BadArg)?;
    let positive = mq > 0.0 && mt > 0.0 && mw > 0.0;
    if n > 10_000_000 || !(0..3).contains(&kind) || !positive || !x.iter().all(|y| (0.0..1.0).contains(y)) {
        return Err(rustler::Error::BadArg);
    }
    let p = gt::Par { kind, rs, mt, mq, mw, c };
    Ok(guarded(env, || {
        let s = gt::sum(&p, &mut x, n);
        if s.is_finite() { (atoms::ok(), (s, x.to_vec())).encode(env) } else { error(env, atoms::non_finite()) }
    }))
}

/// nu_photon_sum({Anti, Neutral}, [s, y, m1, m2, ml, MW, Q, cut], Lattice, N) -> {ok, {Sum, Lattice1}}: N points of the loop of pq_nu_dis (nudis.rs)
#[rustler::nif(schedule = "DirtyCpu")]
fn nu_photon_sum<'a>(env: Env<'a>, kind: (bool, bool), v: Vec<f64>, lattice: Vec<f64>, n: u64) -> NifResult<Term<'a>> {
    let v: [f64; 8] = v.try_into().map_err(|_| rustler::Error::BadArg)?;
    let p = nudis::Par { anti: kind.0, neutral: kind.1, s: v[0], y: v[1], m: [v[2], v[3], v[4]], mw: v[5], q: v[6], cut: v[7] };
    let mut x: [f64; 3] = lattice.try_into().map_err(|_| rustler::Error::BadArg)?;
    if n > 10_000_000 || !x.iter().all(|y| (0.0..1.0).contains(y)) {
        return Err(rustler::Error::BadArg);
    }
    Ok(guarded(env, || {
        let s = nudis::sum(&p, &mut x, n);
        if s.is_finite() { (atoms::ok(), (s, x.to_vec())).encode(env) } else { error(env, atoms::non_finite()) }
    }))
}

/// dy_photon_sum([s, mu, md, mnu, ml, MW, GW, Qu, Qd, Qnu, Ql, cut, top], Bins, Lattice, N) -> {ok, {{Sum, InEnergy, InCosine}, Lattice1}}: N points of the loop of
/// pq_dy_cc (dycc.rs)
#[rustler::nif(schedule = "DirtyCpu")]
fn dy_photon_sum<'a>(env: Env<'a>, v: Vec<f64>, bins: usize, lattice: Vec<f64>, n: u64) -> NifResult<Term<'a>> {
    let v: [f64; 13] = v.try_into().map_err(|_| rustler::Error::BadArg)?;
    let p = dycc::Par { s: v[0], m: [v[1], v[2], v[3], v[4]], mw: v[5], gw: v[6], q: [v[7], v[8], v[9], v[10]], cut: v[11], top: v[12], bins };
    let mut x: [f64; 5] = lattice.try_into().map_err(|_| rustler::Error::BadArg)?;
    if n > 10_000_000 || bins > 1000 || !x.iter().all(|y| (0.0..1.0).contains(y)) {
        return Err(rustler::Error::BadArg);
    }
    Ok(guarded(env, || {
        let s = dycc::sum(&p, &mut x, n);
        if s.0.is_finite() { (atoms::ok(), (s, x.to_vec())).encode(env) } else { error(env, atoms::non_finite()) }
    }))
}

/// dy_photon_angle(Par as dy_photon_sum, Cos, [{D, Weight}], [{Node, Weight}], Panels, Turns) -> {ok, Value}: hard photons at one angle of the lepton (dycc.rs)
#[rustler::nif(schedule = "DirtyCpu")]
fn dy_photon_angle<'a>(env: Env<'a>, v: Vec<f64>, c: f64, ds: Vec<(f64, f64)>, xs: Vec<(f64, f64)>, panels: usize, turns: usize) -> NifResult<Term<'a>> {
    let v: [f64; 13] = v.try_into().map_err(|_| rustler::Error::BadArg)?;
    let p = dycc::Par { s: v[0], m: [v[1], v[2], v[3], v[4]], mw: v[5], gw: v[6], q: [v[7], v[8], v[9], v[10]], cut: v[11], top: v[12], bins: 0 };
    if !(-1.0..=1.0).contains(&c) || ds.len() * xs.len() * panels * turns > 10_000_000 {
        return Err(rustler::Error::BadArg);
    }
    Ok(guarded(env, || {
        let s = dycc::at_angle(&p, c, &ds, &xs, panels, turns);
        if s.is_finite() { (atoms::ok(), s).encode(env) } else { error(env, atoms::non_finite()) }
    }))
}

/// fsr_sum([kind 0 Z | 1 W, ml, M, G, lower, upper mass, cut, pt1, pt2, window lower, upper, cone, limits of both histograms (4)], couplings of the Z to u and
/// d quarks (5 each), luminosities, Bins, Lattice, N) -> {ok, {{Born1, Born2}, {Photon1, Photon2}, Lattice1}}: the loop of pq_dy_fsr (fsr.rs)
#[rustler::nif(schedule = "DirtyCpu")]
fn fsr_sum<'a>(env: Env<'a>, v: Vec<f64>, c: Vec<Vec<f64>>, lum: Vec<Vec<f64>>, bins: usize, lattice: Vec<f64>, n: u64) -> NifResult<Term<'a>> {
    let v: [f64; 16] = v.try_into().map_err(|_| rustler::Error::BadArg)?;
    let mut x: [f64; 8] = lattice.try_into().map_err(|_| rustler::Error::BadArg)?;
    let z = v[0] == 0.0;
    if n > 10_000_000 || bins == 0 || bins > 1000 || lum.len() != if z { 2 } else { 1 } || lum.iter().any(|t| t.len() < 2) || (z && (c.len() != 2 || c.iter().any(|y| y.len() != 5))) {
        return Err(rustler::Error::BadArg);
    }
    let pair = |c: &Vec<f64>| ncpair::Par { s: 0.0, m: [1.0e-4, v[1]], mz: v[2], gz: v[3], q: [0.0, 1.0], c: std::array::from_fn(|i| c[i]), cut: 0.0, pair: 0.0 };
    let p = fsr::Par {
        nc: if z { Some([pair(&c[0]), pair(&c[1])]) } else { None },
        ml: v[1], mass: v[2], width: v[3], range: [v[4], v[5]], cut: v[6], lum, pt: [v[7], v[8]], window: [v[9], v[10]], cone: v[11],
        hist: [[v[12], v[13]], [v[14], v[15]]], bins,
    };
    Ok(guarded(env, || {
        let o = fsr::sum(&p, &mut x, n);
        let ([a, b], [c, d]) = (o.born, o.photon);
        (atoms::ok(), ((a, b), (c, d), x.to_vec())).encode(env)
    }))
}

/// the 20 parameters of the loops below; two more are the charges with which quarks and leptons radiate
fn with_charges(v: Vec<f64>) -> NifResult<([f64; 20], Option<[f64; 2]>)> {
    let charges = if v.len() == 22 { Some([v[20], v[21]]) } else { None };
    let first: Vec<f64> = if charges.is_some() { v[..20].to_vec() } else { v };
    Ok((first.try_into().map_err(|_| rustler::Error::BadArg)?, charges))
}

/// gamma_quark_sum([mq, ml, MV, GV, E, mass, pt+, pt-, eta+, eta-, alpha, norm, limits of four histograms (8)], Neutral, {lnX, [[{V, Slope}]], [[{V, Slope}]], lnScales, SecondBeam},
/// [{Quark, Antiquark, Weight, Class}], [{Quark, Weight, Class, Anti}], Bins, Lattice, N) -> {ok, {[Lowest, Photon, Quarks, TwoPhotonsChanged, TwoPhotons], Lattice1}}: the loop of pq_dy_gq (gq.rs)
#[rustler::nif(schedule = "DirtyCpu")]
#[allow(clippy::too_many_arguments)]
fn gamma_quark_sum<'a>(env: Env<'a>, v: Vec<f64>, neutral: Vec<Vec<f64>>, pdf: (Vec<f64>, Vec<Vec<(f64, f64)>>, Vec<Vec<(f64, f64)>>, Vec<f64>, Vec<usize>), pairs: Vec<(usize, usize, f64, usize)>, quarks: Vec<(usize, f64, usize, bool)>, bins: Vec<usize>, lattice: Vec<f64>, n: u64) -> NifResult<Term<'a>> {
    let (v, charges) = with_charges(v)?;
    let mut x: [f64; 6] = lattice.try_into().map_err(|_| rustler::Error::BadArg)?;
    let bins: [usize; 4] = bins.try_into().map_err(|_| rustler::Error::BadArg)?;
    let neutral: Vec<[f64; 5]> = neutral.into_iter().map(|c| c.try_into().map_err(|_| rustler::Error::BadArg)).collect::<Result<_, _>>()?;
    let (lx, pdf, change, scales, other) = pdf;
    let (m, k) = (other.len(), lx.len());
    if n > 10_000_000 || bins.iter().any(|b| *b == 0 || *b > 1000) || k < 2 || m < 2 || scales.is_empty() || pdf.len() != m * scales.len() || change.len() != pdf.len() || other.iter().any(|i| *i >= m) || pdf.iter().chain(&change).any(|t| t.len() != k) || !(neutral.is_empty() || neutral.len() == 2)
        || pairs.iter().any(|q| q.0 >= m || q.1 >= m || q.3 > 1) || quarks.iter().any(|q| q.0 >= m || q.2 > 1) {
        return Err(rustler::Error::BadArg);
    }
    let p = gq::Par {
        mq: v[0], ml: v[1], mv: v[2], gv: v[3], energy: v[4], mass: v[5], pt: [v[6], v[7]], eta: [v[8], v[9]], alpha: v[10], norm: v[11], charges,
        hist: [[v[12], v[13]], [v[14], v[15]], [v[16], v[17]], [v[18], v[19]]], bins, neutral, lx, pdf, change, scales, other, pairs, quarks,
    };
    Ok(guarded(env, || {
        let o = gq::sum(&p, &mut x, n);
        (atoms::ok(), (o.to_vec(), x.to_vec())).encode(env)
    }))
}

/// z_production_sum([mq, ml, MZ, GZ, E, mass, pt+, pt-, eta+, eta-, cut, norm, limits of four histograms (8)], Neutral, {lnX, [[{V, Slope}]], [[{V, Slope}]], lnScales,
/// SecondBeam}, [{Quark, Antiquark, Weight, Class}], {lnE, [WeakUp, WeakDown], [BetweenUp, BetweenDown]}, Bins, Lattice, N) -> {ok, {[Lowest, Weak, Photons, Changed], Lattice1}}:
/// the loop of pq_dy_z (zpp.rs)
#[rustler::nif(schedule = "DirtyCpu")]
#[allow(clippy::too_many_arguments)]
fn z_production_sum<'a>(env: Env<'a>, v: Vec<f64>, neutral: Vec<Vec<f64>>, pdf: (Vec<f64>, Vec<Vec<(f64, f64)>>, Vec<Vec<(f64, f64)>>, Vec<f64>, Vec<usize>), pairs: Vec<(usize, usize, f64, usize)>, tables: (Vec<f64>, Vec<Vec<Vec<f64>>>, Vec<Vec<Vec<f64>>>), bins: Vec<usize>, lattice: Vec<f64>, n: u64) -> NifResult<Term<'a>> {
    let bad = |_| rustler::Error::BadArg;
    let (v, charges) = with_charges(v)?;
    let mut x: [f64; 8] = lattice.try_into().map_err(bad)?;
    let bins: [usize; 4] = bins.try_into().map_err(|_| rustler::Error::BadArg)?;
    let neutral: Vec<[f64; 5]> = neutral.into_iter().map(|c| c.try_into().map_err(|_| rustler::Error::BadArg)).collect::<Result<_, _>>()?;
    let (lx, pdf, change, scales, other) = pdf;
    let (m, k) = (other.len(), lx.len());
    let (le, weak, between) = tables;
    let angles = weak.first().and_then(|t| t.first()).map_or(0, |r| r.len());
    let whole = |t: &Vec<Vec<Vec<f64>>>| t.len() == 2 && t.iter().all(|c| c.len() == le.len() && c.iter().all(|r| r.len() == angles));
    if n > 10_000_000 || bins.iter().any(|b| *b == 0 || *b > 1000) || k < 2 || m < 2 || scales.is_empty() || pdf.len() != m * scales.len() || change.len() != pdf.len() || other.iter().any(|i| *i >= m)
        || pdf.iter().chain(&change).any(|t| t.len() != k) || neutral.len() != 2 || pairs.iter().any(|q| q.0 >= m || q.1 >= m || q.3 > 1) || le.len() < 4 || angles == 0 || !whole(&weak) || !whole(&between) {
        return Err(rustler::Error::BadArg);
    }
    let two = |t: Vec<Vec<Vec<f64>>>| -> Result<[Vec<Vec<f64>>; 2], rustler::Error> { t.try_into().map_err(|_| rustler::Error::BadArg) };
    let g = gq::Par {
        mq: v[0], ml: v[1], mv: v[2], gv: v[3], energy: v[4], mass: v[5], pt: [v[6], v[7]], eta: [v[8], v[9]], alpha: 0.0, norm: v[11], charges,
        hist: [[v[12], v[13]], [v[14], v[15]], [v[16], v[17]], [v[18], v[19]]], bins, neutral, lx, pdf, change, scales, other, pairs, quarks: vec![],
    };
    let p = zpp::Par { g, cut: v[10], le, weak: two(weak)?, between: two(between)? };
    Ok(guarded(env, || {
        let o = zpp::sum(&p, &mut x, n);
        (atoms::ok(), (o.to_vec(), x.to_vec())).encode(env)
    }))
}

/// w_shift_spectrum({Mass, Width, Power}, {From, To, Steps}, L, Orders, Relative resolution) -> {ok, Numbers}: the loops of pq_w_shift (shift.rs)
#[rustler::nif(schedule = "DirtyCpu")]
fn w_shift_spectrum(env: Env<'_>, boson: (f64, f64, f64), range: (f64, f64, usize), l: f64, orders: usize, resolution: f64) -> NifResult<Term<'_>> {
    let ((w, g, power), (a, b, steps)) = (boson, range);
    let (boson_ok, range_ok) = (w > 0.0 && g > 0.0 && w.is_finite() && g.is_finite() && (0.0..=50.0).contains(&power), a > 0.0 && b > a && b.is_finite() && (1..=20_000).contains(&steps));
    let rest_ok = l.is_finite() && orders <= 20 && (0.0..=1.0).contains(&resolution);
    if !boson_ok || !range_ok || !rest_ok {
        return Err(rustler::Error::BadArg);
    }
    Ok(guarded(env, || {
        let h = (b / a).ln() / steps as f64;
        (atoms::ok(), shift::smear(&shift::photons(&shift::lowest(w, g, power, a, b, steps), h, l, orders), resolution / h)).encode(env)
    }))
}

/// dglap_evolve({Squared charges, Order, Colour, Leptons}, X, Densities, [{H, [{A_s, A}]}]) -> {ok, Densities1}: the loop of pq_dglap (evolve.rs), three pairs of
/// couplings for each step
#[rustler::nif(schedule = "DirtyCpu")]
fn dglap_evolve(env: Env<'_>, setup: (Vec<f64>, usize, f64, f64), x: Vec<f64>, f: Vec<Vec<f64>>, steps: Vec<(f64, Vec<(f64, f64)>)>) -> NifResult<Term<'_>> {
    let ((e2, order, colour, leptons), mut f) = (setup, f);
    let n = x.len();
    if !(6..=1000).contains(&n) || e2.is_empty() || e2.len() > 6 || !(1..=2).contains(&order) || f.len() != 2 * e2.len() + 2 || f.iter().any(|f| f.len() != n) || steps.len() > 10_000
        || x.windows(2).any(|w| w[0] >= w[1]) || x[0] <= 0.0 || x[n - 1] >= 1.0 {
        return Err(rustler::Error::BadArg);
    }
    let steps: Vec<(f64, [(f64, f64); 3])> = steps.into_iter().map(|(h, c)| Ok((h, c.try_into().map_err(|_| rustler::Error::BadArg)?))).collect::<NifResult<_>>()?;
    let s = evolve::Setup { nf: e2.len(), e2, order, colour, leptons };
    Ok(guarded(env, || {
        evolve::evolve(&s, &x, &mut f, &steps);
        (atoms::ok(), &f).encode(env)
    }))
}

/// z_polarized_sum([mq, ml, MZ, GZ, E, mass, pt+, pt-, eta+, eta-, cut, norm, limits of three histograms (6)], Neutral, Densities, Pairs, {lnE, [Weak], [Between]}, Bins,
/// Lattice, N) -> {ok, {[Lowest, Weak, Photons, Changed], Lattice1}}, each [None, First, Both]: the loop of pq_dy_zpol (zpol.rs). Densities as for
/// z_production_sum, twice as many: the differences of the helicities follow; four tables: up quarks of helicity - and +, down quarks
#[rustler::nif(schedule = "DirtyCpu")]
#[allow(clippy::too_many_arguments)]
fn z_polarized_sum<'a>(env: Env<'a>, v: Vec<f64>, neutral: Vec<Vec<f64>>, pdf: (Vec<f64>, Vec<Vec<(f64, f64)>>, Vec<Vec<(f64, f64)>>, Vec<f64>, Vec<usize>), pairs: Vec<(usize, usize, f64, usize)>, tables: (Vec<f64>, Vec<Vec<Vec<f64>>>, Vec<Vec<Vec<f64>>>), bins: Vec<usize>, lattice: Vec<f64>, n: u64) -> NifResult<Term<'a>> {
    let v: [f64; 18] = v.try_into().map_err(|_| rustler::Error::BadArg)?;
    let mut x: [f64; 8] = lattice.try_into().map_err(|_| rustler::Error::BadArg)?;
    let bins: [usize; 3] = bins.try_into().map_err(|_| rustler::Error::BadArg)?;
    let neutral: Vec<[f64; 5]> = neutral.into_iter().map(|c| c.try_into().map_err(|_| rustler::Error::BadArg)).collect::<Result<_, _>>()?;
    let (lx, pdf, change, scales, other) = pdf;
    let (m, k) = (other.len(), lx.len());
    let (le, weak, between) = tables;
    let angles = weak.first().and_then(|t| t.first()).map_or(0, |r| r.len());
    let whole = |t: &Vec<Vec<Vec<f64>>>| t.len() == 4 && t.iter().all(|c| c.len() == le.len() && c.iter().all(|r| r.len() == angles));
    if n > 10_000_000 || bins.iter().any(|b| *b == 0 || *b > 1000) || k < 2 || m < 4 || m % 2 != 0 || scales.is_empty() || pdf.len() != m * scales.len() || change.len() != pdf.len() || other.iter().any(|i| *i >= m)
        || pdf.iter().chain(&change).any(|t| t.len() != k) || neutral.len() != 2 || pairs.iter().any(|q| q.0 >= m / 2 || q.1 >= m / 2 || q.3 > 1) || le.len() < 4 || angles == 0 || !whole(&weak) || !whole(&between) {
        return Err(rustler::Error::BadArg);
    }
    let g = gq::Par {
        mq: v[0], ml: v[1], mv: v[2], gv: v[3], energy: v[4], mass: v[5], pt: [v[6], v[7]], eta: [v[8], v[9]], alpha: 0.0, norm: v[11], charges: None,
        hist: [[0.0, 1.0]; 4], bins: [1; 4], neutral, lx, pdf, change, scales, other, pairs, quarks: vec![],
    };
    let p = zpol::Par { g, hist: [[v[12], v[13]], [v[14], v[15]], [v[16], v[17]]], bins, cut: v[10], le, weak, between };
    Ok(guarded(env, || {
        let o = zpol::sum(&p, &mut x, n);
        let o: Vec<Vec<Vec<f64>>> = o.into_iter().map(|a| a.to_vec()).collect();
        (atoms::ok(), (o, x.to_vec())).encode(env)
    }))
}

/// pair_decay_sum([M, ml, mf, gl, gr, alpha, a, greatest energy], Kind, Bins, Lattice, N) -> {ok, {[Sum | Histograms], Lattice1}}: the loop of pq_pair_emission (pairs.rs).
/// Kind: 0 exact, 1 the first pair radiates, 2 four equal leptons, 3 the factorized form with the parameter a
#[rustler::nif(schedule = "DirtyCpu")]
fn pair_decay_sum(env: Env<'_>, v: Vec<f64>, kind: u8, bins: usize, lattice: Vec<f64>, n: u64) -> NifResult<Term<'_>> {
    let v: [f64; 8] = v.try_into().map_err(|_| rustler::Error::BadArg)?;
    let mut x: [f64; 5] = lattice.try_into().map_err(|_| rustler::Error::BadArg)?;
    if n > 100_000_000 || bins == 0 || bins > 1000 || v[1] <= 0.0 || v[2] <= 0.0 || v[0] <= 2.0 * (v[1] + v[2]) || kind > 3 || (kind == 2 && v[1] != v[2]) {
        return Err(rustler::Error::BadArg);
    }
    let kind = [pairs::Kind::Exact, pairs::Kind::First, pairs::Kind::Equal, pairs::Kind::Factor(v[6])][kind as usize];
    let p = pairs::Par { m: v[0], l: [v[1], v[2]], g: [v[3], v[4]], alpha: v[5], kind, energy: v[7], bins };
    Ok(guarded(env, || {
        let o = pairs::sum(&p, &mut x, n);
        (atoms::ok(), (o, x.to_vec())).encode(env)
    }))
}

/// w_production_sum([ml, mq, MW, GW, E, cut, lower, upper mass, pt, ptnu, eta, limits of three histograms (6), 1 for scales with the photon], [mix2 (4)], {lnX, [[{V, Slope}]], lnScales, SecondBeam},
/// {lnM, [[Weak]]}, {lnM, [Hard]}, Bins, Lattice, N) -> {ok, {[Lowest, Weak, Photons, Quarks, WeakPhotons], Lattice1}}: the loop of pq_dy_w (wpp.rs)
#[rustler::nif(schedule = "DirtyCpu")]
#[allow(clippy::too_many_arguments)]
fn w_production_sum<'a>(env: Env<'a>, v: Vec<f64>, mix: Vec<f64>, pdf: (Vec<f64>, Vec<Vec<(f64, f64)>>, Vec<f64>, Vec<usize>), weak: (Vec<f64>, Vec<Vec<f64>>), hard: (Vec<f64>, Vec<f64>), bins: Vec<usize>, lattice: Vec<f64>, n: u64) -> NifResult<Term<'a>> {
    let v: [f64; 18] = v.try_into().map_err(|_| rustler::Error::BadArg)?;
    let mix: [f64; 4] = mix.try_into().map_err(|_| rustler::Error::BadArg)?;
    let mut x: [f64; 8] = lattice.try_into().map_err(|_| rustler::Error::BadArg)?;
    let bins: [usize; 3] = bins.try_into().map_err(|_| rustler::Error::BadArg)?;
    let angles = weak.1.first().map_or(0, |r| r.len());
    if n > 10_000_000 || bins.iter().any(|b| *b == 0 || *b > 1000) || pdf.0.len() < 2 || pdf.2.is_empty() || pdf.3.len() < 4 || pdf.3.iter().any(|i| *i >= pdf.3.len()) || pdf.1.len() != pdf.3.len() * pdf.2.len() || pdf.1.iter().any(|t| t.len() != pdf.0.len()) || weak.0.len() < 4 || weak.1.len() != weak.0.len()
        || angles == 0 || weak.1.iter().any(|r| r.len() != angles) || hard.0.len() < 4 || hard.1.len() != hard.0.len() {
        return Err(rustler::Error::BadArg);
    }
    let p = wpp::Par {
        ml: v[0], mq: v[1], mw: v[2], gw: v[3], energy: v[4], cut: v[5], range: [v[6], v[7]], pt: [v[8], v[9]], eta: v[10], hist: [[v[11], v[12]], [v[13], v[14]], [v[15], v[16]]], with_photon: v[17] != 0.0,
        lx: pdf.0, pdf: pdf.1, scales: pdf.2, other: pdf.3, mix, lw: weak.0, weak: weak.1, lh: hard.0, hard: hard.1, bins,
    };
    Ok(guarded(env, || {
        let o = wpp::sum(&p, &mut x, n);
        (atoms::ok(), (o.to_vec(), x.to_vec())).encode(env)
    }))
}

/// nc_photon_sum([s, mq, ml, MZ, GZ, Qq, Ql, QqQl, gqL, gqR, glL, glR, cut, pair], Lattice, N) -> {ok, {Sum, Lattice1}}: N points of the loop of pq_dy_nc (ncpair.rs)
#[rustler::nif(schedule = "DirtyCpu")]
fn nc_photon_sum<'a>(env: Env<'a>, v: Vec<f64>, lattice: Vec<f64>, n: u64) -> NifResult<Term<'a>> {
    let v: [f64; 14] = v.try_into().map_err(|_| rustler::Error::BadArg)?;
    let p = ncpair::Par { s: v[0], m: [v[1], v[2]], mz: v[3], gz: v[4], q: [v[5], v[6]], c: [v[7], v[8], v[9], v[10], v[11]], cut: v[12], pair: v[13] };
    let mut x: [f64; 5] = lattice.try_into().map_err(|_| rustler::Error::BadArg)?;
    if n > 10_000_000 || !x.iter().all(|y| (0.0..1.0).contains(y)) {
        return Err(rustler::Error::BadArg);
    }
    Ok(guarded(env, || {
        let s = ncpair::sum(&p, &mut x, n);
        if s.is_finite() { (atoms::ok(), (s, x.to_vec())).encode(env) } else { error(env, atoms::non_finite()) }
    }))
}

/// decay_photon_sum(Kind, [M, m1, m2, gL, gR, alpha, cut, limits of four histograms (8)], [NK, NL, Bins], Lo, Hi) -> {ok, Sums}: rows Lo .. Hi - 1 of the grid of pq_decay_photon (decays.rs)
#[rustler::nif(schedule = "DirtyCpu")]
fn decay_photon_sum<'a>(env: Env<'a>, kind: u8, v: Vec<f64>, n: Vec<usize>, lo: usize, hi: usize) -> NifResult<Term<'a>> {
    let v: [f64; 15] = v.try_into().map_err(|_| rustler::Error::BadArg)?;
    let n: [usize; 3] = n.try_into().map_err(|_| rustler::Error::BadArg)?;
    if kind > 2 || n.iter().any(|x| *x == 0 || *x > 100_000) || n[2] > 1000 || lo > hi || hi > n[0] || !(v[1] >= 0.0 && v[2] >= 0.0 && v[1] + v[2] < v[0]) || !(v[6] > 0.0 && v[6] < 0.5) {
        return Err(rustler::Error::BadArg);
    }
    let p = decays::Par {
        kind, m: v[0], f: [v[1], v[2]], g: [v[3], v[4]], alpha: v[5], cut: v[6], nk: n[0], nl: n[1], bins: n[2],
        range: [[v[7], v[8]], [v[9], v[10]], [v[11], v[12]], [v[13], v[14]]],
    };
    Ok(guarded(env, || {
        let o = decays::sum(&p, lo, hi);
        if o.iter().all(|x| x.is_finite()) { (atoms::ok(), o).encode(env) } else { error(env, atoms::non_finite()) }
    }))
}

/// z_gamma_sum(Kind, [rs, m, MZ, alpha, gL, gR, cut, cos_max], Lattice, N) -> {ok, {Sum, Lattice1}}: N points of the loop of pq_z_gamma (zgamma.rs)
#[rustler::nif(schedule = "DirtyCpu")]
fn z_gamma_sum<'a>(env: Env<'a>, kind: u8, v: Vec<f64>, lattice: Vec<f64>, n: u64) -> NifResult<Term<'a>> {
    let v: [f64; 8] = v.try_into().map_err(|_| rustler::Error::BadArg)?;
    let p = zgamma::Par { kind, rs: v[0], m: v[1], mz: v[2], alpha: v[3], g: (v[4], v[5]), cut: v[6], cos_max: v[7] };
    let mut x: [f64; 5] = lattice.try_into().map_err(|_| rustler::Error::BadArg)?;
    if kind > 2 || n > 10_000_000 || !x.iter().all(|y| (0.0..1.0).contains(y)) {
        return Err(rustler::Error::BadArg);
    }
    Ok(guarded(env, || {
        let s = zgamma::sum(&p, &mut x, n);
        if s.is_finite() { (atoms::ok(), (s, x.to_vec())).encode(env) } else { error(env, atoms::non_finite()) }
    }))
}

type RawMp = (rustler::BigInt, i64);

fn mp_in(x: RawMp) -> mpreal::Mp {
    mpreal::Mp { m: x.0, e: x.1 }
}

/// the operations of a program as pq_mpk:compile/2 numbers them: {Code, Integer, Exponent | Denominator | Slot}
fn mp_program(ops: Vec<(u8, rustler::BigInt, rustler::BigInt)>) -> Option<Vec<mpreal::Op>> {
    use mpreal::Op::*;
    use num_traits::ToPrimitive;
    ops.into_iter()
        .map(|(c, a, b)| {
            Some(match c {
                0 => Const(mpreal::Mp { e: b.to_i64()?, m: a }),
                1 => Rat(a, b),
                2 => Load(a.to_usize()?),
                3 => Store(a.to_usize()?),
                4 => Add,
                5 => Sub,
                6 => Mul,
                7 => Div,
                8 => Pow,
                9 => Neg,
                10 => Sqrt,
                11 => Exp,
                12 => Log,
                13 => Sin,
                14 => Cos,
                15 => Pi,
                16 => EllK,
                17 => EllE,
                18 => EllPi,
                19 => EllKc,
                20 => EllEc,
                21 => EllPic,
                22 => Hyp2f1,
                23 => Atan,
                _ => return None,
            })
        })
        .collect()
}

fn mp_out(env: Env, r: Result<mpreal::Mp, mpreal::Fail>) -> Term {
    match r {
        Ok(x) => (atoms::ok(), (x.m, x.e)).encode(env),
        Err(mpreal::Fail::Domain(f)) => error(env, (atoms::domain(), f)),
        Err(mpreal::Fail::NoConvergence) => (atoms::error(), atoms::no_convergence()).encode(env),
        Err(mpreal::Fail::Cancelled) => (atoms::error(), atoms::cancelled()).encode(env),
        Err(mpreal::Fail::Program) => (atoms::error(), atoms::bad_program()).encode(env),
    }
}

/// mp_eval(Program, Slots, P) -> {ok, {M, E}} | {error, _}: the program's value at P bits
#[rustler::nif(schedule = "DirtyCpu")]
fn mp_eval<'a>(env: Env<'a>, ops: Vec<(u8, rustler::BigInt, rustler::BigInt)>, slots: Vec<RawMp>, p: u64) -> NifResult<Term<'a>> {
    let prog = mp_program(ops).ok_or(rustler::Error::BadArg)?;
    if !(8..=1_000_000).contains(&p) {
        return Err(rustler::Error::BadArg);
    }
    let mut s: Vec<_> = slots.into_iter().map(mp_in).collect();
    Ok(guarded(env, move || mp_out(env, mpreal::run(&prog, &mut s, p))))
}

/// mp_integrate(Program, Slots, Points, P, MaxLevel, Opts) -> {ok, {M, E}} | {error, _}: the integral over slot 0 from the
/// first point to the last, in pieces between the points (increasing), by tanh-sinh quadrature to P bits
#[rustler::nif(schedule = "DirtyCpu")]
fn mp_integrate<'a>(
    env: Env<'a>, ops: Vec<(u8, rustler::BigInt, rustler::BigInt)>, slots: Vec<RawMp>, points: Vec<RawMp>, p: u64, max_level: u32, opts: Term<'a>,
) -> NifResult<Term<'a>> {
    let prog = mp_program(ops).ok_or(rustler::Error::BadArg)?;
    if !(8..=100_000).contains(&p) || max_level > 24 {
        return Err(rustler::Error::BadArg);
    }
    let o = kernel_opts(opts)?;
    let slots: Vec<_> = slots.into_iter().map(mp_in).collect();
    let pts: Vec<_> = points.into_iter().map(mp_in).collect();
    Ok(guarded(env, move || {
        let cancel = cancelled_fn(&o);
        let q = mpreal::Quad { prog: &prog, slots, p, max_level, threads: o.threads, cancel: &cancel };
        mp_out(env, q.integrate(&pts))
    }))
}

/// An element of a Grassmann algebra (grass.rs; pq_grass).
pub struct GrassRes(grass::Grass);

#[rustler::resource_impl]
impl rustler::Resource for GrassRes {}

type RawGrass = (u64, rustler::BigInt, rustler::BigInt);

/// grass_new(Degree, Denominator, [{Key, Re, Im}]) -> Resource: equal keys are summed
#[rustler::nif(schedule = "DirtyCpu")]
fn grass_new(deg: u32, den: rustler::BigInt, terms: Vec<RawGrass>) -> NifResult<ResourceArc<GrassRes>> {
    if deg > grass::MAX_DEG || den == rustler::BigInt::from(0) {
        return Err(rustler::Error::BadArg);
    }
    Ok(ResourceArc::new(GrassRes(grass::Grass::new(deg, den, terms))))
}

/// grass_terms(A) -> {Degree, Denominator, [{Key, Re, Im}]}, sorted by the key
#[rustler::nif(schedule = "DirtyCpu")]
fn grass_terms(a: ResourceArc<GrassRes>) -> (u32, rustler::BigInt, Vec<RawGrass>) {
    (a.0.deg, a.0.den.clone(), a.0.terms.clone())
}

#[rustler::nif]
fn grass_is_zero(a: ResourceArc<GrassRes>) -> bool {
    a.0.terms.is_empty()
}

/// grass_dot(As, Bs) -> Resource: the sum of the products A_i B_i
#[rustler::nif(schedule = "DirtyCpu")]
fn grass_dot(a: Vec<ResourceArc<GrassRes>>, b: Vec<ResourceArc<GrassRes>>) -> NifResult<ResourceArc<GrassRes>> {
    if a.len() != b.len() {
        return Err(rustler::Error::BadArg);
    }
    let pairs: Vec<_> = a.iter().zip(&b).map(|(x, y)| (&x.0, &y.0)).collect();
    Ok(ResourceArc::new(GrassRes(grass::dot(&pairs))))
}

/// grass_diff(A, J) -> Resource: the derivative by the commuting variable J = 1 .. 4
#[rustler::nif(schedule = "DirtyCpu")]
fn grass_diff(a: ResourceArc<GrassRes>, j: u32) -> NifResult<ResourceArc<GrassRes>> {
    if !(1..=4).contains(&j) {
        return Err(rustler::Error::BadArg);
    }
    Ok(ResourceArc::new(GrassRes(a.0.diff(j))))
}

/// grass_part(A, Mask, Right) -> Resource: the coefficient of the product of the generators in Mask
#[rustler::nif(schedule = "DirtyCpu")]
fn grass_part(a: ResourceArc<GrassRes>, gens: u64, right: bool) -> ResourceArc<GrassRes> {
    ResourceArc::new(GrassRes(a.0.part(gens, right)))
}

/// ad_eval(Ops, Inputs, Outputs) -> {ok, [{Rows, Cols, Binary}]} | {error, _}: a program of pq_ad (ad.rs)
#[rustler::nif(schedule = "DirtyCpu")]
fn ad_eval<'a>(env: Env<'a>, ops: Vec<ad::Op>, inputs: Vec<Binary<'a>>, outs: Vec<usize>) -> Term<'a> {
    guarded(env, move || {
        let ins = inputs.iter().map(|b| b.chunks_exact(8).map(|x| f64::from_le_bytes(x.try_into().unwrap())).collect()).collect();
        match ad::run(&ops, ins, &outs) {
            Ok(ms) => {
                let l: Vec<Term> = ms
                    .iter()
                    .map(|m| {
                        let mut bin = rustler::OwnedBinary::new(m.v.len() * 8).expect("binary");
                        for (d, x) in bin.as_mut_slice().chunks_exact_mut(8).zip(&m.v) {
                            d.copy_from_slice(&x.to_le_bytes());
                        }
                        (m.rows, m.cols, bin.release(env)).encode(env)
                    })
                    .collect();
                (atoms::ok(), l).encode(env)
            }
            Err(ad::Fail::NonFinite) => error(env, (atoms::non_finite(), atoms::ad())),
            Err(ad::Fail::Program) => error(env, atoms::bad_program()),
            Err(ad::Fail::Shape) => error(env, atoms::bad_shape()),
        }
    })
}

rustler::init!("pq_nif");
