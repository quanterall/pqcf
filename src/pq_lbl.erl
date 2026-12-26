%% Light-by-light scattering, gamma gamma -> gamma gamma, at one loop in the Standard Model: the helicity amplitudes, the
%% polarised cross sections, and their convolution with two back-scattered photon beams (pq_compton), as at a photon
%% collider. Double precision; the loop integrals are checked against pq_oneloop's arbitrary-precision ones.
%%
%% Amplitudes. Sixteen helicity amplitudes, five of them independent as numbers at one point: F++++(s,t,u),
%% F+-+-(s,t,u) = F++++(u,t,s), F+--+(s,t,u) = F++++(t,s,u), F+++- and F++--. The W and charged-fermion loops are
%% those of Jikia and Tkabladze (https://arxiv.org/abs/hep-ph/9312228) and van der Bij and Glover, in the form of
%% Gounaris, Porfyriadis and Renard (https://arxiv.org/abs/hep-ph/9902230), eqs. (A.9)-(A.14), in terms of
%% B0(s; m, m), C0(0, 0, s; m, m, m) and D0(0, 0, 0, 0, s, t; m, m, m, m).
%%
%% Loop integrals. With x = 4 m^2, b(v) = sqrt(1 - x/v) and q = sqrt(1 - x/s - x/t), m^2 -> m^2 - i eps:
%%   B0(s) = 2 - log m^2 - b L,   C0(s) = L^2 / (2 s),   L = log((b + 1)/(b - 1)),
%%   D0(s, t) = 2/(s t q) {2 log^2((q + b(s))/(q + b(t))) + log((q - b(s))/(q + b(s))) log((q - b(t))/(q + b(t)))
%%              - pi^2/2 + sum_(b = b(s), b(t)) [2 Li2((b - 1)/(q + b)) - 2 Li2(-(q - b)/(b + 1)) - log^2((b + 1)/(q + b))]}
%% (the massless-leg box of Davydychev, https://arxiv.org/abs/hep-ph/9307323). For a light loop (an electron at 300 GeV
%% has x/s = 1e-11) the differences b - 1 and q - b lose every digit, so they are computed as
%%   b(v) - 1 = -(x/v)/(b(v) + 1),   q - b(s) = -(x/t)/(q + b(s)),   q - b(t) = -(x/s)/(q + b(t)),
%% exact identities. For the same reason the infinitesimal eps is carried in the imaginary part alone.
%%
%% Cross sections (hep-ph/9902230, eqs. (10)-(16)), for photon beams with Stokes parameters xi2, xi3 at azimuths phi:
%%   dsigma = L {s0 + <xi2 xi2'> s22 + [<xi3> cos 2phi + <xi3'> cos 2phi'] s3
%%               + <xi3 xi3'> [s33 cos 2(phi + phi') + s33' cos 2(phi - phi')]
%%               + [<xi2 xi3'> sin 2phi' - <xi3 xi2'> sin 2phi] s23}.
%% They include the factor 1/2 for the two identical photons, so an integral over the whole range of cos theta* is the
%% cross section.
%%
%% The angular cut is on both photons' angles in the laboratory (the electrons' centre of mass). In rapidities it is
%% |y*| + |eta| < Y: y* the photons' rapidity in their own centre of mass, eta = log(x1/x2)/2 the pair's, tanh Y the
%% cut on |cos theta|. That is the reading of arXiv:2507.06791 (https://arxiv.org/abs/2507.06791) and arXiv:2201.04350
%% (https://arxiv.org/abs/2201.04350) that gives their published totals; the same cut on theta* gives twice as much.
%%
%% Units: GeV for energies and masses, fb for cross sections.
-module(pq_lbl).
-export([parameters/0, amplitudes/2, amplitudes/3, cross_sections/2, cross_sections/3, total/3, total/4,
         distribution/5, distribution/6, b0/2, c0/2, d0/3]).
-export_type([parameters/0]).

-type cx() :: {float(), float()}.
%% fermions: {mass, number of colours, charge}
-type parameters() :: #{alpha := float(), mw := float() | none, fermions := [{number(), pos_integer(), float()}]}.
-type amplitudes() :: #{pppp := cx(), pmpm := cx(), pmmp := cx(), pppm := cx(), ppmm := cx()}.

-define(EPS, 1.0e-40).
-define(GEV2_FB, 3.8937937e11).
-define(PI, 3.141592653589793).

%% the input of arXiv:2507.06791 and arXiv:2201.04350: alpha(0) scheme, their masses
-spec parameters() -> parameters().
parameters() ->
    U = 2 / 3, D = 1 / 3,
    #{alpha => 1 / 137.035990996, mw => 80.45149,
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
            Mw -> [{1.0, w_loop(loop(S, T, U, Mw * Mw))}]
        end,
    Loops = W ++ [{Nc * math:pow(Q, 4), f_loop(loop(S, T, U, M * M))} || {M, Nc, Q} <- Fs],
    Sum = lists:foldl(fun({K, Vs}, Acc) -> [cadd(A, cscale(K, V)) || {A, V} <- lists:zip(Acc, Vs)] end,
                      lists:duplicate(5, {0.0, 0.0}), Loops),
    maps:from_list(lists:zip([pppp, pmpm, pmmp, pppm, ppmm], [cscale(Al * Al, A) || A <- Sum])).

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

%%% Loop integrals with one mass m in the loop and massless external photons; v, s, t =/= 0

%% the finite part at mu = 1 (it drops out of every amplitude)
-spec b0(number(), number()) -> cx().
b0(V, M2) -> csub({2 - math:log(M2), 0.0}, cmul(beta(V, M2), big_l(V, M2))).

-spec c0(number(), number()) -> cx().
c0(V, M2) -> L = big_l(V, M2), cscale(1 / (2 * V), cmul(L, L)).

%% D0(s, t) = D0(t, s); s and t not both positive
-spec d0(number(), number(), number()) -> cx().
d0(S, T, M2) ->
    not (S > 0 andalso T > 0) orelse error({pq_lbl, {not_physical, S, T}}),
    Xs = ratio(S, M2), Xt = ratio(T, M2),
    Bs = beta(S, M2), Bt = beta(T, M2),
    Q = csqrt(csub(csub({1.0, 0.0}, Xs), Xt)),
    Qs = cadd(Q, Bs), Qt = cadd(Q, Bt),
    % q - b(s) and q - b(t), without the cancellation
    Ms = cneg(cdiv(Xt, Qs)), Mt = cneg(cdiv(Xs, Qt)),
    L0 = clog(cdiv(Qs, Qt)),
    Part = fun(B, X, Qp, Qm) ->
                   B1 = cadd(B, {1.0, 0.0}),
                   Lb = clog(cdiv(B1, Qp)),
                   csum([cscale(2, li2(cneg(cdiv(X, cmul(B1, Qp))))), cscale(-2, li2(cneg(cdiv(Qm, B1)))),
                         cneg(cmul(Lb, Lb))])
           end,
    Sum = csum([cscale(2, cmul(L0, L0)), cmul(clog(cdiv(Ms, Qs)), clog(cdiv(Mt, Qt))), {-?PI * ?PI / 2, 0.0},
                Part(Bs, Xs, Qs, Ms), Part(Bt, Xt, Qt, Mt)]),
    cscale(2 / (S * T), cdiv(Sum, Q)).

%% 4 (m^2 - i eps) / v
ratio(V, M2) -> X = 4 * M2 / V, {X, -X * ?EPS}.
beta(V, M2) -> csqrt(csub({1.0, 0.0}, ratio(V, M2))).
%% log((b + 1)/(b - 1)) = log(-(b + 1)^2 / x)
big_l(V, M2) -> B1 = cadd(beta(V, M2), {1.0, 0.0}), clog(cneg(cdiv(cmul(B1, B1), ratio(V, M2)))).

%%% Cross sections

cross_sections(S, C) -> cross_sections(S, C, parameters()).

%% dsigma/dcos theta* in fb at s = S, cos theta* = C, for each combination of the photons' polarisations
-spec cross_sections(number(), number(), parameters()) ->
          #{s0 := float(), s22 := float(), s3 := float(), s33 := float(), s33p := float(), s23 := float()}.
cross_sections(S, C, Par) ->
    #{pppp := A, pmpm := B, pmmp := D, pppm := X, ppmm := Y} = amplitudes(S, -S * (1 - C) / 2, Par),
    % F++.. , F+-.. , F-+.. , F--.. over the final helicities ++, +-, -+, --
    PP = [A, X, X, Y], PM = [X, B, D, X], MP = [X, D, B, X], MM = [Y, X, X, A],
    N = ?GEV2_FB / (128 * ?PI * S),
    Dot = fun(V, W) -> csum([cmul(P, conj(Q)) || {P, Q} <- lists:zip(V, W)]) end,
    {P2, _} = Dot(PP, PP), {M2, _} = Dot(PM, PM),
    {S3, _} = Dot(PP, MP), {S33, _} = Dot(PM, MP), {S33p, _} = Dot(PP, MM), {_, S23} = Dot(PP, PM),
    #{s0 => N * (P2 + M2), s22 => N * (P2 - M2), s3 => -2 * N * S3, s33 => N * S33, s33p => N * S33p,
      s23 => 2 * N * S23}.

total(Beam1, Beam2, Sqrts) -> total(Beam1, Beam2, Sqrts, #{}).

%% The cross section in fb per e- e- flux of two pq_compton beams at the collider energy Sqrts = 2 E.
%% Options: cos_max, the cut |cos theta| < cos_max on both photons in the laboratory (default cos 30 degrees); m_min,
%% the least invariant mass (20 GeV); nodes, the Gauss-Legendre nodes per piece and dimension (24); parameters.
-spec total(pq_compton:beam(), pq_compton:beam(), number(), map()) -> float().
total(B1, B2, Sqrts, Opts) ->
    #{m_min := Mmin, nodes := N} = O = options(Opts),
    case m_max(B1, B2, Sqrts) of
        Mmax when Mmax =< Mmin -> 0.0;
        Mmax -> gauss(fun(LogM) -> M = math:exp(LogM), M * dm(M, B1, B2, Sqrts, O) end,
                      pieces(math:log(Mmin), math:log(Mmax), [math:log(X) || X <- mass_breaks(B1, B2, Sqrts, O)]), N)
    end.

distribution(Var, Value, Beam1, Beam2, Sqrts) -> distribution(Var, Value, Beam1, Beam2, Sqrts, #{}).

%% dsigma/dVar at Value within the same cuts: mass (fb/GeV), pt (fb/GeV, the photons' transverse momentum) or cos_theta
%% (fb, the laboratory angle of one photon; the other passes the cut too)
-spec distribution(mass | pt | cos_theta, number(), pq_compton:beam(), pq_compton:beam(), number(), map()) -> float().
distribution(mass, M, B1, B2, Sqrts, Opts) ->
    #{m_min := Mmin} = O = options(Opts),
    case M > Mmin andalso M < m_max(B1, B2, Sqrts) of true -> dm(M, B1, B2, Sqrts, O); false -> 0.0 end;
distribution(pt, Pt, B1, B2, Sqrts, Opts) when Pt > 0 ->
    % M = 2 pt cosh y*, at fixed pt: dM dcos = dpt dy* 2 cosh y* / cosh^2 y*, integrated over y* = arcosh(M / 2 pt)
    #{m_min := Mmin, y := Y, nodes := N} = O = options(Opts),
    Lo = case Mmin > 2 * Pt of true -> acosh(Mmin / (2 * Pt)); false -> 0.0 end,
    Mmax = m_max(B1, B2, Sqrts),
    case Mmax > 2 * Pt andalso min(Y, acosh(Mmax / (2 * Pt))) of
        Hi when is_float(Hi), Hi > Lo ->
            Breaks = [acosh(M / (2 * Pt)) || M <- mass_breaks(B1, B2, Sqrts, O), M > 2 * Pt]
                ++ edge_breaks(fun(Ys) -> h(2 * Pt * math:cosh(Ys), B1, B2, Sqrts) - (Y - Ys) end, Lo, Hi),
            gauss(fun(Ys) ->
                          M = 2 * Pt * math:cosh(Ys),
                          2 * 2 / math:cosh(Ys) * at(M, Ys, B1, B2, Sqrts, O)
                  end, pieces(Lo, Hi, Breaks), N);
        _ -> 0.0
    end;
distribution(cos_theta, C, B1, B2, Sqrts, Opts) ->
    % the photon at rapidity y3 = eta + y* in the laboratory, the other at y4 = eta - y*: |y4| < Y bounds eta
    #{m_min := Mmin, cos_max := Cm, y := Y, nodes := N} = O = options(Opts),
    Mmax = m_max(B1, B2, Sqrts),
    case abs(C) < Cm andalso Mmax > Mmin of
        false -> 0.0;
        true ->
            Y3 = atanh(C),
            {Le, He} = {(Y3 - Y) / 2, (Y3 + Y) / 2},
            At = fun(M) ->
                         {H1, H2} = eta_range(M, B1, B2, Sqrts),
                         case {max(Le, -H2), min(He, H1)} of
                             {A, B} when A < B ->
                                 gauss(fun(Eta) ->
                                               Ys = Y3 - Eta,
                                               Ch = math:cosh(Ys),
                                               Cs = cross_sections(M * M, math:tanh(Ys), maps:get(parameters, O)),
                                               weigh(Cs, B1, B2, pol(M, Eta, B1, B2, Sqrts)) / (Ch * Ch)
                                       end, [{A, B}], max(8, N div 2));
                             _ -> 0.0
                         end
                 end,
            Edge = [Mk || E <- [Le, He], Mk <- [Sqrts * maps:get(x_max, B1) * math:exp(-E),
                                               Sqrts * maps:get(x_max, B2) * math:exp(E)]],
            % dcos theta / dy3 = 1 / cosh^2 y3
            math:pow(math:cosh(Y3), 2) *
                gauss(fun(LogM) -> M = math:exp(LogM), Tau = M * M / (Sqrts * Sqrts), 2 * Tau * At(M) end,
                      pieces(math:log(Mmin), math:log(Mmax), [math:log(X) || X <- Edge ++ mass_breaks(B1, B2, Sqrts, O)]), N)
    end.

%% dsigma/dM = (2 tau / M) int dy* / cosh^2 y* int deta ..., tau = M^2 / s = x1 x2, dx1 dx2 = dtau deta
dm(M, B1, B2, Sqrts, #{y := Y, nodes := N} = O) ->
    Brk = edge_breaks(fun(Ys) -> h(M, B1, B2, Sqrts) - (Y - Ys) end, 0.0, Y),
    2 * M / (Sqrts * Sqrts)
        * gauss(fun(Ys) -> Ch = math:cosh(Ys), 2 / (Ch * Ch) * dcos(M, Ys, B1, B2, Sqrts, O) end,
                pieces(0.0, Y, Brk), max(8, N div 2)).

%% as dcos/6 with the factor 2 tau / M of dM
at(M, Ys, B1, B2, Sqrts, O) -> 2 * M / (Sqrts * Sqrts) * dcos(M, Ys, B1, B2, Sqrts, O).

%% the cross sections at (M, y*) weighted with the beams' luminosity and polarisations, over |eta| < Y - |y*|
dcos(M, Ys, B1, B2, Sqrts, #{y := Y, nodes := N, parameters := Par}) ->
    {H1, H2} = eta_range(M, B1, B2, Sqrts),
    case {max(Ys - Y, -H2), min(Y - Ys, H1)} of
        {A, B} when A < B ->
            Pol = gauss_list(fun(Eta) -> pol(M, Eta, B1, B2, Sqrts) end, A, B, 2 * N),
            weigh(cross_sections(M * M, math:tanh(Ys), Par), B1, B2, Pol);
        _ -> 0.0
    end.

%% x1 = sqrt(tau) e^eta =< x_max of beam 1, x2 = sqrt(tau) e^-eta =< x_max of beam 2: -H2 < eta < H1
eta_range(M, #{x_max := X1}, #{x_max := X2}, Sqrts) -> {math:log(X1 * Sqrts / M), math:log(X2 * Sqrts / M)}.
h(M, B1, B2, Sqrts) -> {H1, H2} = eta_range(M, B1, B2, Sqrts), min(H1, H2).
m_max(#{x_max := X1}, #{x_max := X2}, Sqrts) -> Sqrts * math:sqrt(X1 * X2).

%% the products of the two beams' densities: n n', n xi2 n' xi2', n xi3 n', n n' xi3', n xi3 n' xi3', n xi2 n' xi3',
%% n xi3 n' xi2'
pol(M, Eta, B1, B2, Sqrts) ->
    R = M / Sqrts,
    {N1, C1, L1} = pq_compton:spectrum(B1, R * math:exp(Eta)),
    {N2, C2, L2} = pq_compton:spectrum(B2, R * math:exp(-Eta)),
    [N1 * N2, C1 * C2, L1 * N2, N1 * L2, L1 * L2, C1 * L2, L1 * C2].

weigh(#{s0 := S0, s22 := S22, s3 := S3, s33 := S33, s33p := S33p, s23 := S23}, #{phi := F1}, #{phi := F2},
      [NN, CC, LN, NL, LL, CL, LC]) ->
    NN * S0 + CC * S22 + (LN * math:cos(2 * F1) + NL * math:cos(2 * F2)) * S3
        + LL * (S33 * math:cos(2 * (F1 + F2)) + S33p * math:cos(2 * (F1 - F2)))
        + (CL * math:sin(2 * F2) - LC * math:sin(2 * F1)) * S23.

options(Opts) ->
    O = maps:merge(#{cos_max => math:sqrt(3) / 2, m_min => 20.0, nodes => 24, parameters => parameters()}, Opts),
    #{cos_max := C, m_min := M} = O,
    C > 0 andalso C < 1 andalso M > 0 orelse error({pq_lbl, {cuts, C, M}}),
    O#{y => atanh(C)}.

%% where the integrand over M is not smooth: the loops' thresholds 2 m, and where the beams' hard edge meets the cut
mass_breaks(#{x_max := X1}, #{x_max := X2}, Sqrts, #{y := Y, parameters := #{fermions := Fs} = Par}) ->
    [2 * M || M <- [M || {M, _, _} <- Fs] ++ [Mw || Mw <- [maps:get(mw, Par, none)], Mw =/= none]]
        ++ [Sqrts * X * math:exp(-Y) || X <- [X1, X2]].

%% the zero of an increasing function of y* in (Lo, Hi), if it has one
edge_breaks(F, Lo, Hi) ->
    case F(Lo) < 0 andalso F(Hi) > 0 of
        true -> [bisect(F, Lo, Hi, 60)];
        false -> []
    end.
bisect(_, Lo, Hi, 0) -> (Lo + Hi) / 2;
bisect(F, Lo, Hi, K) ->
    Mid = (Lo + Hi) / 2,
    case F(Mid) < 0 of true -> bisect(F, Mid, Hi, K - 1); false -> bisect(F, Lo, Mid, K - 1) end.

%%% Gauss-Legendre quadrature

pieces(Lo, Hi, Breaks) ->
    Ps = [Lo] ++ lists:usort([B || B <- Breaks, B > Lo, B < Hi]) ++ [Hi],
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

%%% Complex numbers {Re, Im}. The parts are never mixed by rounding, so an infinitesimal imaginary part survives.

cadd({A, B}, {C, D}) -> {A + C, B + D}.
csub({A, B}, {C, D}) -> {A - C, B - D}.
cneg({A, B}) -> {-A, -B}.
conj({A, B}) -> {A, -B}.
cscale(K, {A, B}) -> {K * A, K * B}.
cmul({A, B}, {C, D}) -> {A * C - B * D, A * D + B * C}.
cdiv({A, B}, {C, D}) -> N = C * C + D * D, {(A * C + B * D) / N, (B * C - A * D) / N}.
csum(L) -> lists:foldl(fun cadd/2, {0.0, 0.0}, L).
clog({A, B}) -> {0.5 * math:log(A * A + B * B), math:atan2(B, A)}.
%% the principal root, its smaller part from the larger
csqrt({A, B}) ->
    R = math:sqrt((abs(A) + math:sqrt(A * A + B * B)) / 2),
    case A >= 0 of
        true -> {R, B / (2 * R)};
        false when B < 0 -> {-B / (2 * R), -R};
        false -> {B / (2 * R), R}
    end.

%% the dilogarithm: to |z| =< 1 and Re z =< 1/2, then the Bernoulli series in -log(1 - z)
li2({A, B} = Z) ->
    Zeta2 = ?PI * ?PI / 6,
    One = {1.0, 0.0},
    case {A * A + B * B > 1, A > 0.5} of
        {true, _} -> L = clog(cneg(Z)), csub(cscale(-0.5, cmul(L, L)), cadd({Zeta2, 0.0}, li2_series(cdiv(One, Z))));
        {false, true} ->
            W = csub(One, Z),
            case W of
                {+0.0, _} -> {Zeta2, 0.0};
                _ -> csub(csub({Zeta2, 0.0}, cmul(clog(Z), clog(W))), li2_series(W))
            end;
        _ -> li2_series(Z)
    end.
li2_series({A, _} = Z) when A > 0.5 -> li2(Z);
li2_series(Z) ->
    U = cneg(log1m(Z)), U2 = cmul(U, U),
    {Sum, _} = lists:foldl(fun(B, {S, T}) -> T1 = cmul(T, U2), {cadd(S, cscale(B, T1)), T1} end,
                           {csub(U, cscale(0.25, U2)), U},
                           % B_2k / (2k + 1)!
                           [1 / 36, -1 / 3600, 1 / 211680, -1 / 10886400, 1 / 526901760, -4.0647616451442255e-11,
                            8.921691020456453e-13, -1.9939295860721076e-14, 4.518980029619918e-16, -1.0356517612181247e-17]),
    Sum.
%% log(1 - z), to full precision for small z
log1m({A, B}) when A * A + B * B < 1.0e-4 ->
    Z = {A, B},
    {S, _} = lists:foldl(fun(K, {S0, P}) -> P1 = cmul(P, Z), {csub(S0, cscale(1 / K, P1)), P1} end,
                         {{0.0, 0.0}, {1.0, 0.0}}, lists:seq(1, 9)),
    S;
log1m({A, B}) -> clog({1 - A, -B}).
