%% Weak corrections of order alpha to e- e+ -> gamma Z with polarised beams, on-shell scheme with alpha(0) (or G_mu): everything of
%% order alpha but the diagrams with a virtual photon (pq_ee_qed). Relative to the Born cross section, for the electron's coupling g,
%%   delta = alpha/(4 pi) (g^2 V_Z + [left] W / (2 sw^2) + triangles + counterterms).
%%   V_Z: the Z between the electron's lines, with the wave function. W: four structures with the outer Z's couplings to the W, to
%% W and Goldstone boson, to the electron and to the neutrino over g-. Both derived in PQCF: traces in d dimensions and reduction to
%% master integrals (comparison/ee/one_loop/weak_gz.erl writes pq_ee_weak_gz_table). Counterterms: pq_ew.
%%   Triangles: s-channel photon and Z to gamma Z through fermions, one axial and two vector couplings. With conserved vector
%% currents one integral is left (pq_ew:triangle/3), and its interference with the Born amplitude, summed over polarisations, is
%% 32 z (s + z) I(s, z) for the axial coupling in the s-channel and -32 s (s + z) I(z, s) for that of the outer Z, times + for a
%% right-handed and - for a left-handed electron. The anomaly cancels in each family.
%%   The Z's width is neglected in the loops. All poles in d - 4 cancel (poles/3, a test).
-module(pq_ee_weak_gz).
-export([delta/4, helicity_deltas/2, relative/4, poles/3, triangles/3]).
-export([integral/2, tadpole/0, massless/1, bubble_t/1, tanh_sinh/3]).  % for pq_ee_weak_zz

-import(pq_eps, [coefficient/4, re_pow/2, li2/1, from/2, plus/2, times/2, inverse/1]).

-define(PI, 3.141592653589793).
-define(Q, 16777216).                                                   % s, t and z are rounded to 1/Q, in units of the boson's mass squared
-define(ZETA3, 1.2020569031595942).

%% the correction in per cent of the Born cross section; options: cos_max (default 0.9), parameters (those of pq_ew), scheme
%% (alpha0, the default, or gmu: relative to a Born cross section with alpha(G_mu)^2, the loops still with alpha(0))
-spec delta(gamma_z, number(), {number(), number()}, map()) -> float().
delta(gamma_z, E, {P1, P2}, Opts) when abs(P1) =< 1, abs(P2) =< 1, P1 * P2 < 1 ->
    #{'-+' := Dl, '+-' := Dr} = helicity_deltas(E, Opts), P = parameters(Opts), {Gl, Gr, _} = pq_ee_born:couplings(P),
    L = (1 - P1) * (1 + P2) * Gl * Gl, R = (1 + P1) * (1 - P2) * Gr * Gr,
    (L * Dl + R * Dr) / (L + R).

%% for an electron of helicity - or +, per cent
-spec helicity_deltas(number(), map()) -> #{'-+' := float(), '+-' := float()}.
helicity_deltas(E, Opts) ->
    C = maps:get(cos_max, Opts, 0.9), C > 0 andalso C < 1 orelse error({pq_ee_weak_gz, {cos_max, C}}),
    #{alpha := Al, mw := Mw, mz := Mz} = P = parameters(Opts), E > Mz orelse error({pq_ee_weak_gz, {below_threshold, E}}),
    Model = pq_ew:model(P), Ct = pq_ew:counterterms(Model), Sc = E * E / (Mw * Mw), Z = maps:get(z, Model),
    Shift = case maps:get(scheme, Opts, alpha0) of alpha0 -> 0; gmu -> element(2, pq_ew:delta_r(Model)) end,
    % cos theta = tanh y; the Born cross section and the corrections are even in it
    N = 16, Y = math:atanh(C),
    {B, L, R} =
        lists:foldl(fun(I, {A0, A1, A2}) ->
                            X = math:tanh(I * Y / N), T = -(Sc - Z) * (1 - X) / 2, U = Z - Sc - T,
                            F = (1 - X * X) * (T * T + U * U + 2 * Sc * Z) / (T * U) * (if I =:= 0; I =:= N -> 1; true -> 2 + 2 * (I rem 2) end),
                            {Dl, Dr} = relative(Sc, T, Model, Ct), {A0 + F, A1 + F * Dl, A2 + F * Dr}
                    end, {0, 0, 0}, lists:seq(0, N)),
    K = 100 * Al / (4 * ?PI), #{'-+' => K * (L / B - 2 * Shift), '+-' => K * (R / B - 2 * Shift)}.

parameters(Opts) -> maps:merge(pq_ew:parameters(), maps:get(parameters, Opts, #{})).

%% the corrections {left, right} at s and t in units of mW^2, without alpha/(4 pi)
-spec relative(float(), float(), pq_ew:model(), map()) -> {float(), float()}.
relative(S, T, Model, Ct) ->
    {L, R} = expansions(S, T, Model, Ct), {Tl, Tr} = triangles(S, T, Model), {lists:nth(3, L) + Tl, lists:nth(3, R) + Tr}.

%% the coefficients of 1/eps^2 and 1/eps that must vanish, for the two helicities
-spec poles(float(), float(), pq_ew:model()) -> [float()].
poles(S, T, Model) -> {[A, B | _], [C, D | _]} = expansions(S, T, Model, pq_ew:counterterms(Model)), [A, B, C, D].

expansions(S, T, #{sw := Sw, cw := Cw, z := Z} = Model, #{ze := Ze, aa := Aa, za := Za, az := Az, zz := Zz, gm := Dm, gp := Dp}) ->
    {Gm, Gp} = pq_ew:couplings(-1, -0.5, Model), {Gn, _} = pq_ew:couplings(0, 0.5, Model),
    Wave = times({0, [2.0]}, times(times({0, [-4.0, 8.0, -4.0]}, inverse({0, [4.0, -2.0]})), tadpole())),
    Vz = plus(loops(z, S / Z, T / Z, 1.0), Wave),
    W = lists:foldl(fun(X, Acc) -> plus(X, Acc) end, Wave, [times({0, [K]}, loops(G, S, T, Z)) || {G, K} <- [{w1, -Cw / Sw / Gm}, {w2, Sw / Cw / Gm}, {w3, 1.0}, {n, Gn / Gm}]]),
    % twice the counterterm of the amplitude over the Born amplitude: photon vertex 1, Z vertex g
    Counter = fun(G, Dg) ->
                      F = fun(I) -> [A, B, C, D, E, H] = [element(I, X) || X <- [Ze, Aa, Za, Az, Zz, Dg]], 4 * A + B + G * C + D / G + E + 2 * H / G end,
                      {-1, [F(1), F(2)]}
              end,
    Fin = fun(X) -> lists:sublist(from(-2, X), 3) end,
    {Fin(plus(Counter(Gm, Dm), plus(times({0, [Gm * Gm]}, Vz), times({0, [1 / (2 * Sw * Sw)]}, W)))), Fin(plus(Counter(Gp, Dp), times({0, [Gp * Gp]}, Vz)))}.

%% the fermion triangles' part {left, right}, a finite sum over complete families
-spec triangles(float(), float(), pq_ew:model()) -> {float(), float()}.
triangles(S, T, #{z := Z, fermions := Fs} = Model) ->
    U = Z - S - T, B = 4 * (T * T + U * U + 2 * S * Z) / (T * U), {Gm, Gp} = pq_ew:couplings(-1, -0.5, Model),
    F = fun(G) ->
                lists:sum([begin
                               {M, P} = pq_ew:couplings(Q, I3, Model), V = (P + M) / 2, A = (P - M) / 2,
                               Outer = -32 * S * (S + Z) * pq_ew:triangle(Z, S, Ms), Inner = 32 * Z * (S + Z) * pq_ew:triangle(S, Z, Ms),
                               N * Q * A * (Q * Outer / S / G - V * (Outer + Inner) / (S - Z))
                           end || {N, Q, I3, Ms} <- Fs, Q /= 0]) * 2 / B
        end,
    {-F(Gm), F(Gp)}.

%% 2 Re (one loop x Born) / Born^2 of one table, both orders of the bosons
loops(G, S0, T0, Z0) ->
    [S, T, Z] = [round(X * ?Q) || X <- [S0, T0, Z0]], U = Z - S - T,
    T < 0 andalso U < 0 orelse error({pq_ee_weak_gz, {not_physical, S0, T0}}),
    [{born, N, D} | Rows] = pq_ee_weak_gz_table:table(G),
    F = fun(X, Y) ->
                Inv = {S / ?Q, X / ?Q, Y / ?Q, Z / ?Q},
                lists:foldl(fun({I, A, C}, Acc) -> plus(Acc, times(coefficient(A, C, [S, X, Z], ?Q), master(G, I, Inv))) end, {-2, []}, Rows)
        end,
    times({0, [case G of n -> 1.0; _ -> 2.0 end]}, times(plus(F(T, U), F(U, T)), inverse(coefficient(N, D, [S, T, Z], ?Q)))).

%% Gamma(1 + eps) / r_Gamma, see pq_ee_weak
tadpole() -> times({0, [1.0, 0.0, ?PI * ?PI / 6, 2 * ?ZETA3]}, {-1, [1.0, 1.0, 1.0, 1.0]}).

master(z, {1, 0, 0, 0}, _) -> tadpole();
master(z, {1, 0, 1, 0}, {_, T, _, _}) -> bubble_t(T);
master(z, {0, 1, 0, 1}, {S, _, _, _}) -> massless(S);
master(z, {0, 0, 1, 1}, {_, _, _, Z}) -> massless(Z);
master(z, {1, 1, 0, 1}, {S, _, _, _}) -> {0, [(?PI * ?PI / 6 - li2(1 + S)) / S]};
master(z, {1, 0, 1, 1}, {_, T, _, Z}) -> {0, [integral(massive_z, {T, Z})]};
master(z, {1, 1, 1, 1}, {S, T, _, Z}) -> box_z(S, T, Z);
master(n, I, _) when I =:= {0, 0, 1, 0}; I =:= {0, 0, 0, 1} -> tadpole();
master(n, {1, 1, 0, 0}, {_, _, _, Z}) -> massless(Z);
master(n, {1, 0, 1, 0}, {_, T, _, _}) -> bubble_t(T);
master(n, {0, 1, 0, 1}, {_, _, U, _}) -> bubble_t(U);
master(n, {1, 1, 1, 0}, {_, T, _, Z}) -> {0, [integral(massive_z, {T, Z})]};
master(n, {1, 1, 0, 1}, {_, _, U, Z}) -> {0, [integral(massive_z, {U, Z})]};
master(n, {1, 0, 1, 1}, {_, T, _, _}) -> {0, [-li2(T) / T]};
master(n, {0, 1, 1, 1}, {_, _, U, _}) -> {0, [-li2(U) / U]};
master(n, {1, 1, 1, 1}, {_, T, U, Z}) -> {0, [integral(box_nn, {T, U, Z})]};
master(_, {0, 1, 0, 0}, _) -> tadpole();
master(_, {1, 0, 1, 0}, {_, T, _, _}) -> bubble_t(T);
master(_, {0, 1, 0, 1}, {S, _, _, _}) -> {-1, [1.0, pq_ew:b0(S, 1.0, 1.0)]};
master(_, {0, 0, 1, 1}, {_, _, _, Z}) -> {-1, [1.0, pq_ew:b0(Z, 1.0, 1.0)]};
master(_, {1, 1, 1, 0}, {_, T, _, _}) -> {0, [-li2(T) / T]};
master(_, {1, 1, 0, 1}, {S, _, _, _}) -> {0, [2 * pq_ew:c0(S) / S]};
master(_, {1, 0, 1, 1}, {_, T, _, Z}) -> {0, [integral(massive_w, {T, Z})]};
master(_, {0, 1, 1, 1}, {S, _, _, Z}) -> {0, [(pq_ew:c0(S) - pq_ew:c0(Z)) / (S - Z)]};
master(_, {1, 1, 1, 1}, {S, T, _, Z}) -> {0, [integral(box_w, {S, T, Z})]}.

massless(S) -> times({-1, [math:pow(2, K) || K <- lists:seq(0, 7)]}, re_pow(math:log(S), 1)).

%% one massless and one massive line to the order eps, real parts: for t > 1 the logarithm has the imaginary part - pi
bubble_t(T) ->
    A = 1 - T, L = math:log(abs(A)), Pi2 = if T > 1 -> ?PI * ?PI; true -> 0 end, X = 2 + A / T * (L + li2(-T / A)), Sq = (2 - A * (L * L - Pi2 - 2 * L + 2)) / T,
    times({0, [1.0, 0.0, ?PI * ?PI / 6, 2 * ?ZETA3]}, {-1, [1.0, 2 + A / T * L, 1 + Sq / 2 + X]}).

%% three massless lines and the inner Z, a leg with z = 1: box 10 of https://arxiv.org/abs/0712.1851
box_z(S, T, Z) ->
    L = math:log(Z / ((1 - T) * S)),
    times({0, [1 / (S * T - S + Z)]},
          {-1, [L, li2(1 + (1 - T) / Z) - li2(1 + 1 / S) + 2 * li2(T) - 2 * li2(1 - Z / S) + 2 * li2(1 - Z / (S * (1 - T))) - 2 * math:log(1 - T) * L]}).

%% finite integrals left as one Feynman parameter, real parts:
%%   massive_z: legs t, z, 0, the massive line between t and 0;   massive_w: a neutrino and two W, legs t, z, 0;
%%   box_nn: two neutrinos and two W, legs 0, z;                  box_w: a neutrino and three W, z a leg next to s
-spec integral(massive_z | massive_w | box_nn | box_w, tuple()) -> float().
integral(massive_z, {T, Z}) ->
    F = fun(X) -> B = 1 + X * (1 - T), D = X * (T - Z - X * Z), R = D / B,
                  if abs(R) < 1.0e-8 -> (1 - R / 2) / B; true -> math:log(max(1.0e-300, abs((1 + X) * (1 - X * Z) / B))) / D end end,
    X0 = 1 / Z, -(tanh_sinh(F, 0.0, X0) + tanh_sinh(F, X0, 2 * X0) + tanh_sinh(fun(Y) -> F(1 / Y) / (Y * Y) end, 0.0, 1 / (2 * X0)));
integral(massive_w, {T, Z}) ->
    -tanh_sinh(fun(X) -> A = 1 - X * T, R = (1 - X * (1 - X) * Z) / A - 1, (if abs(R) < 1.0e-9 -> 1 - R / 2; true -> math:log(1 + R) / R end) / A end, 0.0, 1.0);
integral(box_nn, {T, U, Z}) ->
    tanh_sinh(fun(X) -> P = (1 - X * T) * (1 - (1 - X) * U), math:log(P / Z) / (P + Z) end, 0.0, 1.0);
integral(box_w, {S, T, Z}) ->
    F = fun(Y) ->
                P = Y * S + (1 - Y) * Z, D = P * P - 4 * S, Q = math:sqrt(max(abs(D), 1.0e-16)),   % the limit at the threshold is finite
                G = if D > 0 -> fun(X) -> math:log(abs((2 * S * X - P - Q) / (2 * S * X - P + Q))) end; true -> fun(X) -> 2 * math:atan((2 * S * X - P) / Q) end end,
                (G(Y) - G(0.0)) / Q / (1 - (1 - Y) * T)
        end,
    Y0 = (2 * math:sqrt(S) - Z) / (S - Z),
    if Y0 > 0, Y0 < 1 -> tanh_sinh(F, 0.0, Y0) + tanh_sinh(F, Y0, 1.0); true -> tanh_sinh(F, 0.0, 1.0) end.

%% integrable singularities at the ends
tanh_sinh(F, A, B) ->
    H = 0.05, M = (B - A) / 2,
    H * lists:sum([begin
                       X = K * H, U = ?PI / 2 * math:sinh(X), Ch = math:cosh(U), D = math:exp(-abs(U)) / Ch,
                       Y = if U < 0 -> A + M * D; true -> B - M * D end, W = M * ?PI / 2 * math:cosh(X) / (Ch * Ch),
                       if W < 1.0e-30; Y =< A; Y >= B -> 0.0; true -> W * F(Y) end
                   end || K <- lists:seq(-90, 90)]).
