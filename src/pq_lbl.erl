%% Light-by-light scattering, gamma gamma -> gamma gamma, at one loop in the Standard Model: the helicity amplitudes, the
%% polarised cross sections, and their convolution with two back-scattered photon beams (pq_compton), as at a photon
%% collider. The convolution also takes gamma gamma -> gamma Z (pq_lbl_z), option final => az, and gamma
%% gamma -> Z Z (pq_lbl_zz), final => zz. Double precision; the loop
%% integrals are pq_loop64's.
%%
%% Amplitudes. Sixteen helicity amplitudes, five of them independent as numbers at one point: F++++(s,t,u),
%% F+-+-(s,t,u) = F++++(u,t,s), F+--+(s,t,u) = F++++(t,s,u), F+++- and F++--. The W and charged-fermion loops are
%% those of Jikia and Tkabladze (https://arxiv.org/abs/hep-ph/9312228) and van der Bij and Glover, in the form of
%% Gounaris, Porfyriadis and Renard (https://arxiv.org/abs/hep-ph/9902230), eqs. (A.9)-(A.14), in terms of
%% B0(s; m, m), C0(0, 0, s; m, m, m) and D0(0, 0, 0, 0, s, t; m, m, m, m).
%%
%% Cross sections (hep-ph/9902230, eqs. (10)-(16)), for photon beams with Stokes parameters xi2, xi3 at azimuths phi:
%%   dsigma = L {s0 + <xi2 xi2'> s22 + [<xi3> cos 2phi + <xi3'> cos 2phi'] s3
%%               + <xi3 xi3'> [s33 cos 2(phi + phi') + s33' cos 2(phi - phi')]
%%               + [<xi2 xi3'> sin 2phi' - <xi3 xi2'> sin 2phi] s23}.
%% They include the factor 1/2 for the two identical photons, so an integral over the whole range of cos theta* is the
%% cross section; likewise for Z Z. For gamma Z there is no such factor, and s3 and s23 differ between the beams (s3p, s23p).
%%
%% The angular cut is on both final particles' polar angles in the laboratory (the electrons' centre of mass),
%% |cos theta| < tanh Y. With y* the photon's rapidity in the pair's own centre of mass and eta = log(x1/x2)/2 the pair's,
%% it is |eta + y*| < Y for the photon and |eta - yz| < Yz for the other particle, of mass MZ and momentum p:
%%   sinh yz = p tanh y* / mT,   sinh Yz = pt sinh Y / mT,   pt = p / cosh y*,   mT^2 = MZ^2 + pt^2,
%% which for a second photon are yz = y*, Yz = Y, together |y*| + |eta| < Y; for Z Z both obey the second form.
%% That is the reading of arXiv:2507.06791
%% (https://arxiv.org/abs/2507.06791) and arXiv:2201.04350 (https://arxiv.org/abs/2201.04350) that gives their published
%% totals; the same cut on theta* gives twice as much for two photons.
%%
%% Units: GeV for energies and masses, fb for cross sections.
-module(pq_lbl).
-export([parameters/0, amplitudes/2, amplitudes/3, cross_sections/2, cross_sections/3, total/3, total/4,
         distribution/5, distribution/6]).
-export_type([parameters/0]).

-import(pq_loop64, [b0/2, c0/2, d0/3, lin/1, cadd/2, cscale/2, cmul/2, conj/1, csum/1]).

-type cx() :: pq_loop64:cx().
%% two_loop (gamma gamma only): adds the interference with a gluon (alpha_s) or photon (alpha_v) exchanged in the loops of these
%% fermions, taken as massless (pq_lbl_two_loop)
%% fermions: {mass, number of colours, |charge|}; sw2 (gamma Z only) defaults to 1 - mw^2/mz^2; mh for Z Z
-type parameters() :: #{alpha := float(), mw := float() | none, mz => float(), mh => float(), sw2 => float(),
                        fermions := [{number(), pos_integer(), float()}],
                        two_loop => #{alpha_s := float(), alpha_v := float(), fermions := [{number(), pos_integer(), float()}]}}.
-type amplitudes() :: #{pppp := cx(), pmpm := cx(), pmmp := cx(), pppm := cx(), ppmm := cx()}.

-define(GEV2_FB, 3.8937937e11).
-define(PI, 3.141592653589793).

%% the input of arXiv:2507.06791 and arXiv:2201.04350: alpha(0) scheme, their masses
-spec parameters() -> parameters().
parameters() ->
    U = 2 / 3, D = 1 / 3,
    #{alpha => 1 / 137.035990996, mw => 80.45149, mz => 91.18670, mh => 125.0,
      fermions => [{0.51099907e-3, 1, 1.0}, {0.105658389, 1, 1.0}, {1.77705, 1, 1.0},
                   {0.062, 3, U}, {0.083, 3, D}, {1.5, 3, U}, {0.215, 3, D}, {173.8, 3, U}, {4.7, 3, D}]}.

%%% Amplitudes

amplitudes(S, T) -> amplitudes(S, T, parameters()).

%% at s > 0, t < 0, u = -s - t < 0
-spec amplitudes(number(), number(), parameters()) -> amplitudes().
amplitudes(S0, T0, #{alpha := Al, fermions := Fs} = Par) ->
    S = float(S0), T = float(T0), U = -S - T,
    S > 0 andalso T < 0 andalso U < 0 orelse error({pq_lbl, {not_physical, S0, T0}}),
    W = case maps:get(mw, Par, none) of
            none -> [];
            Mw -> [{1.0, loop_amplitudes(w, S, T, U, Mw * Mw)}]
        end,
    Loops = W ++ [{Nc * math:pow(Q, 4), loop_amplitudes(f, S, T, U, M * M)} || {M, Nc, Q} <- Fs],
    Sum = lists:foldl(fun({K, Vs}, Acc) -> [cadd(A, cscale(K, V)) || {A, V} <- lists:zip(Acc, Vs)] end,
                      lists:duplicate(5, {0.0, 0.0}), Loops),
    maps:from_list(lists:zip([pppp, pmpm, pmmp, pppm, ppmm], [cscale(Al * Al, A) || A <- Sum])).

%% a heavy loop by its expansion: the closed forms cancel to order (s/m^2)^2
loop_amplitudes(w, S, T, _, M2) when 4 * S < M2 -> [{A, 0.0} || A <- pq_lbl_low:w_loop(S, T, M2)];
loop_amplitudes(f, S, T, _, M2) when 4 * S < M2 -> [{A, 0.0} || A <- pq_lbl_low:f_loop(S, T, M2)];
loop_amplitudes(w, S, T, U, M2) -> w_loop(loop(S, T, U, M2));
loop_amplitudes(f, S, T, U, M2) -> f_loop(loop(S, T, U, M2)).

%% one loop's integrals; Bk, Ck by invariant, Dk by the invariant left out (D0(t, u) is ds)
loop(S, T, U, M2) ->
    Ds = d0(T, U, M2), Dt = d0(S, U, M2), Du = d0(S, T, M2),
    #{m2 => M2, s => {S, b0(S, M2), c0(S, M2), Ds}, t => {T, b0(T, M2), c0(T, M2), Dt},
      u => {U, b0(U, M2), c0(U, M2), Du}, sum => cadd(cadd(Ds, Dt), Du)}.

w_loop(#{m2 := M, s := S, t := T, u := U, sum := Sum} = L) ->
    PPPP = fun({A, _, _, Da}, {B, Bb, Cb, _}, {C, Bc, Cc, _}) ->
                   csum([{12.0, 0.0}, cscale(-12 * (1 + 2 * C / A), Bc), cscale(-12 * (1 + 2 * B / A), Bb),
                         cscale(24 * M * B * C / A, Da),
                         cscale(16 * (1 - 1.5 * M / A - 0.75 * B * C / (A * A)),
                                csum([cscale(2 * B, Cb), cscale(2 * C, Cc), cscale(-B * C, Da)])),
                         cscale(8 * (A - M) * (A - 3 * M), Sum)])
           end,
    [PPPP(S, T, U), PPPP(U, T, S), PPPP(T, S, U), w_pppm(L), w_ppmm(L)].

w_pppm(#{m2 := M, s := {S, _, Cs, Ds}, t := {T, _, Ct, Dt}, u := {U, _, Cu, Du}, sum := Sum}) ->
    csum([{-12.0, 0.0}, cscale(24 * M * M, Sum),
          cscale(12 * M * S * T * U, csum([cscale(1 / (U * U), Du), cscale(1 / (T * T), Dt), cscale(1 / (S * S), Ds)])),
          cscale(-24 * M * (1 / S + 1 / T + 1 / U), csum([cscale(T, Ct), cscale(U, Cu), cscale(S, Cs)]))]).

w_ppmm(#{m2 := M, sum := Sum}) -> cadd({-12.0, 0.0}, cscale(24 * M * M, Sum)).

f_loop(#{m2 := M, s := S, t := T, u := U} = L) ->
    PPPP = fun({A, _, _, Da}, {B, Bb, Cb, Db}, {C, Bc, Cc, Dc}) ->
                   K = (B * B + C * C) / (A * A),
                   csum([{-8.0, 0.0}, cscale(8 * (1 + 2 * C / A), Bc), cscale(8 * (1 + 2 * B / A), Bb),
                         cscale(-8 * (K - 4 * M / A), cadd(cscale(B, Cb), cscale(C, Cc))),
                         cscale(8 * M * (A - 2 * M), cadd(Db, Dc)),
                         cscale(-4 * (4 * M * M - (2 * A * M + B * C) * K + 4 * M * B * C / A), Da)])
           end,
    [PPPP(S, T, U), PPPP(U, T, S), PPPP(T, S, U), cscale(-2 / 3, w_pppm(L)), cscale(-2 / 3, w_ppmm(L))].

%%% Cross sections

cross_sections(S, C) -> cross_sections(S, C, parameters()).

%% dsigma/dcos theta* in fb at s = S, cos theta* = C, for each combination of the photons' polarisations
-spec cross_sections(number(), number(), parameters()) ->
          #{s0 := float(), s22 := float(), s3 := float(), s33 := float(), s33p := float(), s23 := float(),
            s3p := float(), s23p := float()}.
cross_sections(S, C, #{two_loop := Two, alpha := Al} = Par) ->
    % one loop and its interference with two loops, without the square of two loops
    T = -S * (1 - C) / 2, A = amplitudes(S, T, Par), B = pq_lbl_two_loop:amplitudes(S, T, Two#{alpha => Al}),
    maps:merge_with(fun(_, X, Y) -> X - Y end, combine(S, maps:merge_with(fun(_, X, Y) -> cadd(X, Y) end, A, B)), combine(S, B));
cross_sections(S, C, Par) -> combine(S, amplitudes(S, -S * (1 - C) / 2, Par)).

combine(S, #{pppp := A, pmpm := B, pmmp := D, pppm := X, ppmm := Y}) ->
    % F++.. , F+-.. , F-+.. , F--.. over the final helicities ++, +-, -+, --
    PP = [A, X, X, Y], PM = [X, B, D, X], MP = [X, D, B, X], MM = [Y, X, X, A],
    N = ?GEV2_FB / (128 * ?PI * S),
    Dot = fun(V, W) -> csum([cmul(P, conj(Q)) || {P, Q} <- lists:zip(V, W)]) end,
    {P2, _} = Dot(PP, PP), {M2, _} = Dot(PM, PM),
    {S3, _} = Dot(PP, MP), {S33, _} = Dot(PM, MP), {S33p, _} = Dot(PP, MM), {_, S23} = Dot(PP, PM),
    #{s0 => N * (P2 + M2), s22 => N * (P2 - M2), s3 => -2 * N * S3, s33 => N * S33, s33p => N * S33p,
      s23 => 2 * N * S23, s3p => -2 * N * S3, s23p => 2 * N * S23}.

total(Beam1, Beam2, Sqrts) -> total(Beam1, Beam2, Sqrts, #{}).

%% The cross section in fb per e- e- flux of two pq_compton beams at the collider energy Sqrts = 2 E.
%% Options: final, aa (default), az or zz; cos_max, the cut |cos theta| < cos_max on both particles in the laboratory
%% (default cos 30 degrees); m_min, the least invariant mass (default 20 GeV for aa, 100 for az, 200 for zz); nodes, the
%% Gauss-Legendre nodes per piece and dimension (24); parameters.
-spec total(pq_compton:beam(), pq_compton:beam(), number(), map()) -> float().
total(B1, B2, Sqrts, Opts) ->
    #{m_min := Mmin, nodes := N} = O = options(Opts),
    case m_max(B1, B2, Sqrts) of
        Mmax when Mmax =< Mmin -> 0.0;
        Mmax -> gauss(fun(LogM) -> M = math:exp(LogM), M * dm(M, B1, B2, Sqrts, O) end,
                      pieces(math:log(Mmin), math:log(Mmax), [math:log(X) || X <- mass_breaks(B1, B2, Sqrts, O)]), N)
    end.

distribution(Var, Value, Beam1, Beam2, Sqrts) -> distribution(Var, Value, Beam1, Beam2, Sqrts, #{}).

%% dsigma/dVar at Value within the same cuts: mass (fb/GeV), pt (fb/GeV, the transverse momentum) or cos_theta (fb, the
%% laboratory angle of the photon, for aa and zz of one of the two; the other particle passes the cut too)
-spec distribution(mass | pt | cos_theta, number(), pq_compton:beam(), pq_compton:beam(), number(), map()) -> float().
distribution(mass, M, B1, B2, Sqrts, Opts) ->
    #{m_min := Mmin} = O = options(Opts),
    case M > Mmin andalso M < m_max(B1, B2, Sqrts) of true -> dm(M, B1, B2, Sqrts, O); false -> 0.0 end;
distribution(pt, Pt, B1, B2, Sqrts, Opts) when Pt > 0 ->
    % p = pt cosh y*, M = E3(p) + E4(p): at fixed pt, dM dcos = dpt dy* (dM/dp) / cosh y*, dM/dp = p M / (E3 E4)
    #{m_min := Mmin, masses := {Ma, Mb} = Mz, nodes := N} = O = options(Opts),
    En = fun(P, X) -> math:sqrt(P * P + X * X) end,
    Mass = fun(Ys) -> P = Pt * math:cosh(Ys), En(P, Ma) + En(P, Mb) end,
    YsOf = fun(M) -> acosh(max(1.0, momentum(M, Mz) / Pt)) end,
    Mmax = m_max(B1, B2, Sqrts),
    case Mmax > Mmin andalso momentum(Mmax, Mz) > Pt of
        false -> 0.0;
        true ->
            {Lo, Hi} = {YsOf(Mmin), YsOf(Mmax)},
            Ms = [YsOf(M) || M <- mass_breaks(B1, B2, Sqrts, O), momentum(M, Mz) > Pt],
            F = fun(Ys) ->
                        M = Mass(Ys), P = Pt * math:cosh(Ys),
                        P * M / (En(P, Ma) * En(P, Mb)) / math:cosh(Ys) * 2 * M / (Sqrts * Sqrts) *
                            dcos(M, Ys, B1, B2, Sqrts, O)
                end,
            Side = fun(A, B, Brk) ->
                           Edges = fun(Ys) -> edges(Mass(Ys), Ys, B1, B2, Sqrts, O) end,
                           gauss(F, pieces(A, B, Brk ++ kinks(Edges, A, B)), N)
                   end,
            Side(Lo, Hi, Ms) + case Ma == Mb of
                                   true -> Side(Lo, Hi, Ms);
                                   false -> Side(-Hi, -Lo, [-X || X <- Ms])
                               end
    end;
distribution(cos_theta, C, B1, B2, Sqrts, Opts) ->
    % the first particle at the laboratory pseudorapidity y3: sinh y3 = (mT3/pt) sinh(eta + ya) gives eta at each y*
    #{m_min := Mmin, cos_max := Cm, nodes := N, masses := {Ma, _}} = O = options(Opts),
    Mmax = m_max(B1, B2, Sqrts),
    case abs(C) < Cm andalso Mmax > Mmin of
        false -> 0.0;
        true ->
            Y3 = atanh(C),
            EtaOf = fun(M, Ys) ->
                            P = momentum(M, maps:get(masses, O)), Pt = P / math:cosh(Ys), Mt = math:sqrt(Ma * Ma + Pt * Pt),
                            Lab = asinh(Pt * math:sinh(Y3) / Mt),
                            {Lab - asinh(P * math:tanh(Ys) / Mt), Pt * math:cosh(Y3) / (Mt * math:cosh(Lab))}
                    end,
            % positive where eta is in the beams' range and the other particle passes
            Room = fun(M, Ys) ->
                           {Eta, _} = EtaOf(M, Ys), {[L1, _, L3], [U1, _, U3]} = bounds(M, Ys, B1, B2, Sqrts, O),
                           [Eta - L1, Eta - L3, U1 - Eta, U3 - Eta]
                   end,
            At = fun(M) ->
                         {Lo, Hi} = ys_range(M, B1, B2, Sqrts, O),
                         gauss(fun(Ys) ->
                                       case lists:min(Room(M, Ys)) > 0 of
                                           false -> 0.0;
                                           true ->
                                               {Eta, Jac} = EtaOf(M, Ys),
                                               weigh(sections(M * M, math:tanh(Ys), O), B1, B2, pol(M, Eta, B1, B2, Sqrts))
                                                   * Jac / math:pow(math:cosh(Ys), 2)
                                       end
                               end, pieces(Lo, Hi, kinks(fun(Ys) -> Room(M, Ys) end, Lo, Hi)), max(8, N div 2))
                 end,
            % dcos theta / dy3 = 1 / cosh^2 y3
            math:pow(math:cosh(Y3), 2) *
                gauss(fun(LogM) -> M = math:exp(LogM), Tau = M * M / (Sqrts * Sqrts), 2 * Tau * At(M) end,
                      pieces(math:log(Mmin), math:log(Mmax),
                             cos_edges(Y3, Mmin, Mmax, B1, B2, Sqrts, O)
                             ++ [math:log(X) || X <- mass_breaks(B1, B2, Sqrts, O)]), N)
    end.

%% the log M where the end of the beams' range meets the other particle's cut, for a massless first particle (y* = y3 - eta);
%% for a massive one the sum over M runs over this kink, at some cost in accuracy
cos_edges(Y3, Mmin, Mmax, B1, B2, Sqrts, #{masses := {Ma, Mb}} = O) when Ma == 0 ->
    kinks(fun(LogM) ->
                  M = math:exp(LogM), {H1, H2} = eta_range(M, B1, B2, Sqrts),
                  [Lz - abs(Eta - Yz) || Eta <- [H1, -H2], {Yz, Lz} <- [window(Mb, M, Y3 - Eta, O)]]
          end, math:log(max(Mmin, Mb * 1.0001)), math:log(Mmax));
cos_edges(_, _, _, _, _, _, _) -> [].

%% dsigma/dM = (2 tau / M) int dy* / cosh^2 y* int deta ..., tau = M^2 / s = x1 x2, dx1 dx2 = dtau deta
dm(M, B1, B2, Sqrts, #{y := Y, nodes := N} = O) ->
    {Lo, Hi, K} = case ys_range(M, B1, B2, Sqrts, O) of {_, Y} -> {0.0, Y, 2}; {A, B} -> {A, B, 1} end,
    Brk = kinks(fun(Ys) -> edges(M, Ys, B1, B2, Sqrts, O) end, Lo, Hi),
    2 * M / (Sqrts * Sqrts)
        * gauss(fun(Ys) -> K / math:pow(math:cosh(Ys), 2) * dcos(M, Ys, B1, B2, Sqrts, O) end,
                pieces(Lo, Hi, Brk), max(8, N div 2)).

%% where some eta can pass. Two particles of equal mass both pass only if |y*| < Y (for eta = 0 the cut is |y*| < Y, and
%% any other eta narrows it), and y* and -y* are then the same; a photon beside a Z passes for some |eta| < h if |y*| < Y + h
ys_range(_, _, _, _, #{y := Y, masses := {M, M}}) -> {-Y, Y};
ys_range(M, B1, B2, Sqrts, #{y := Y}) -> {H1, H2} = eta_range(M, B1, B2, Sqrts), {-Y - H1, Y + H2}.

%% the cross sections at (M, y*) weighted with the beams' luminosity and polarisations, over the eta that pass
dcos(M, Ys, B1, B2, Sqrts, #{nodes := N} = O) ->
    {Los, His} = bounds(M, Ys, B1, B2, Sqrts, O),
    case {lists:max(Los), lists:min(His)} of
        {A, B} when A < B ->
            Pol = gauss_list(fun(Eta) -> pol(M, Eta, B1, B2, Sqrts) end, A, B, 2 * N),
            weigh(sections(M * M, math:tanh(Ys), O), B1, B2, Pol);
        _ -> 0.0
    end.

%% the lower and the upper bounds on eta: the beams' range, the first particle's cut, the other's
bounds(M, Ys, B1, B2, Sqrts, #{masses := {Ma, Mb}} = O) ->
    {H1, H2} = eta_range(M, B1, B2, Sqrts),
    {Ya, La} = window(Ma, M, Ys, O), {Yb, Lb} = window(Mb, M, Ys, O),
    {[-H2, -La - Ya, Yb - Lb], [H1, La - Ya, Yb + Lb]}.

%% the functions of y* whose zeros are the kinks of the integral over eta: two bounds crossing, or the range closing
edges(M, Ys, B1, B2, Sqrts, O) ->
    {[L1, L2, L3] = Los, [H1, H2, H3] = His} = bounds(M, Ys, B1, B2, Sqrts, O),
    [L1 - L2, L1 - L3, L2 - L3, H1 - H2, H1 - H3, H2 - H3, lists:min(His) - lists:max(Los)].

%% the rapidity in the pair's centre of mass of a particle of mass Mass at the angle tanh y*, and the half-width of the
%% laboratory rapidities its cut allows
window(Mass, _, Ys, #{y := Y}) when Mass == 0 -> {Ys, Y};
window(Mass, M, Ys, #{masses := Ms, y := Y}) ->
    P = momentum(M, Ms), Pt = P / math:cosh(Ys), Mt = math:sqrt(Mass * Mass + Pt * Pt),
    {asinh(P * math:tanh(Ys) / Mt), asinh(Pt * math:sinh(Y) / Mt)}.

momentum(M, {Mz, Mz}) -> math:sqrt(max(0.0, M * M / 4 - Mz * Mz));
momentum(M, {_, Mz}) -> (M * M - Mz * Mz) / (2 * M).

sections(S, C, #{final := aa, parameters := Par}) -> cross_sections(S, C, Par);
sections(S, C, #{final := az, parameters := Par}) -> pq_lbl_z:cross_sections(S, C, Par);
sections(S, C, #{final := zz, parameters := Par}) -> pq_lbl_zz:cross_sections(S, C, Par).

%% x1 = sqrt(tau) e^eta =< x_max of beam 1, x2 = sqrt(tau) e^-eta =< x_max of beam 2: -H2 < eta < H1
eta_range(M, #{x_max := X1}, #{x_max := X2}, Sqrts) -> {math:log(X1 * Sqrts / M), math:log(X2 * Sqrts / M)}.
m_max(#{x_max := X1}, #{x_max := X2}, Sqrts) -> Sqrts * math:sqrt(X1 * X2).

%% the products of the two beams' densities: n n', n xi2 n' xi2', n xi3 n', n n' xi3', n xi3 n' xi3', n xi2 n' xi3',
%% n xi3 n' xi2'
pol(M, Eta, B1, B2, Sqrts) ->
    R = M / Sqrts,
    {N1, C1, L1} = pq_compton:spectrum(B1, R * math:exp(Eta)),
    {N2, C2, L2} = pq_compton:spectrum(B2, R * math:exp(-Eta)),
    [N1 * N2, C1 * C2, L1 * N2, N1 * L2, L1 * L2, C1 * L2, L1 * C2].

weigh(#{s0 := S0, s22 := S22, s3 := S3, s3p := S3p, s33 := S33, s33p := S33p, s23 := S23, s23p := S23p},
      #{phi := F1}, #{phi := F2}, [NN, CC, LN, NL, LL, CL, LC]) ->
    NN * S0 + CC * S22 + LN * math:cos(2 * F1) * S3 + NL * math:cos(2 * F2) * S3p
        + LL * (S33 * math:cos(2 * (F1 + F2)) + S33p * math:cos(2 * (F1 - F2)))
        + CL * math:sin(2 * F2) * S23 - LC * math:sin(2 * F1) * S23p.

options(Opts) ->
    Par = maps:get(parameters, Opts, parameters()),
    Z = maps:get(mz, Par, 0.0),
    {{Ma, Mb} = Ms, Mdef} = case maps:get(final, Opts, aa) of
                     aa -> {{0.0, 0.0}, 20.0};
                     az -> {{0.0, Z}, max(100.0, Z)};
                     zz -> {{Z, Z}, max(200.0, 2 * Z)};
                     F -> error({pq_lbl, {final, F}})
                 end,
    O = maps:merge(#{final => aa, cos_max => math:sqrt(3) / 2, m_min => Mdef, nodes => 24, parameters => Par}, Opts),
    #{cos_max := C, m_min := M} = O,
    C > 0 andalso C < 1 andalso M > 0 andalso M >= Ma + Mb orelse error({pq_lbl, {cuts, C, M}}),
    O#{y => atanh(C), masses => Ms}.

%% where the integrand over M is not smooth: the loops' thresholds 2 m, and where the beams' hard edge meets the cut
mass_breaks(#{x_max := X1}, #{x_max := X2}, Sqrts, #{y := Y, parameters := #{fermions := Fs} = Par}) ->
    [2 * M || M <- [M || {M, _, _} <- Fs] ++ [Mw || Mw <- [maps:get(mw, Par, none)], Mw =/= none]]
        ++ [Sqrts * X * math:exp(-Y) || X <- [X1, X2]].

%% the zeros in (Lo, Hi) of the functions F returns as a list, found by their sign changes on a grid and bisection
kinks(F, Lo, Hi) when Hi > Lo ->
    N = 24,
    Pts = [Lo + (Hi - Lo) * K / N || K <- lists:seq(0, N)],
    Rows = [{X, F(X)} || X <- Pts],
    lists:append([[bisect(fun(X) -> lists:nth(I, F(X)) end, A, B, Va < 0, 50)
                   || {I, Va, Vb} <- lists:zip3(lists:seq(1, length(Fa)), Fa, Fb), (Va < 0) =/= (Vb < 0)]
                  || {{A, Fa}, {B, Fb}} <- lists:zip(lists:droplast(Rows), tl(Rows))]);
kinks(_, _, _) -> [].

bisect(_, A, B, _, 0) -> (A + B) / 2;
bisect(F, A, B, Neg, K) ->
    Mid = (A + B) / 2,
    case (F(Mid) < 0) =:= Neg of true -> bisect(F, Mid, B, Neg, K - 1); false -> bisect(F, A, Mid, Neg, K - 1) end.

%%% Gauss-Legendre quadrature

pieces(Lo, Hi, Breaks) ->
    Eps = 1.0e-9 * (Hi - Lo),                               % coinciding breaks differ by the bisection's rounding
    In = lists:foldl(fun(B, [P | _] = Acc) when B - P > Eps, Hi - B > Eps -> [B | Acc]; (_, Acc) -> Acc end, [Lo], lists:usort(Breaks)),
    Ps = lists:reverse([Hi | In]),
    lists:zip(lists:droplast(Ps), tl(Ps)).

gauss(F, Pieces, N) ->
    Rule = rule(N),
    lists:sum([(B - A) / 2 * lists:sum([W * F((A + B) / 2 + (B - A) / 2 * X) || {X, W} <- Rule]) || {A, B} <- Pieces]).

gauss_list(F, A, B, N) ->
    H = (B - A) / 2,
    [First | Rest] = [[H * W * V || V <- F((A + B) / 2 + H * X)] || {X, W} <- rule(N)],
    lists:foldl(fun(L, Acc) -> [P + Q || {P, Q} <- lists:zip(L, Acc)] end, First, Rest).

%% nodes and weights on [-1, 1], computed once per process
rule(N) ->
    case get({?MODULE, rule, N}) of
        undefined ->
            R = [node(math:cos(?PI * (I - 0.25) / (N + 0.5)), N, 20) || I <- lists:seq(1, N)],
            put({?MODULE, rule, N}, R),
            R;
        R -> R
    end.
node(X, N, K) ->
    {P, P1} = legendre(N, X),
    D = N * (X * P - P1) / (X * X - 1),
    case K of
        0 -> {X, 2 / ((1 - X * X) * D * D)};
        _ -> X1 = X - P / D, node(X1, N, case abs(X1 - X) < 1.0e-15 of true -> 0; false -> K - 1 end)
    end.
legendre(N, X) ->
    lists:foldl(fun(K, {P, P1}) -> {((2 * K - 1) * X * P - (K - 1) * P1) / K, P} end, {X, 1.0}, lists:seq(2, N)).

atanh(X) -> 0.5 * math:log((1 + X) / (1 - X)).
acosh(X) -> math:log(X + math:sqrt(max(0.0, X * X - 1))).
asinh(X) -> math:log(abs(X) + math:sqrt(X * X + 1)) * case X < 0 of true -> -1; false -> 1 end.
