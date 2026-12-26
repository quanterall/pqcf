%% Weak corrections of order alpha to e- e+ -> Z Z with polarised beams, on-shell scheme with alpha(0) (or G_mu): everything of order
%% alpha but the diagrams with a virtual photon (pq_ee_qed). For the electron's coupling g, relative to the Born cross section,
%%   delta = alpha/(4 pi) (g^2 V_Z + V_H/(sw cw)^2 + [left] W/(2 sw^2) + triangles + counterterms).
%%   V_Z: a Z between the electron's lines; V_H: a Z - Higgs boson - Z line, each end on an outer Z; W: the outer bosons on the
%% electron, the neutrino, the W, and through W and Goldstone boson, with the couplings over g-. All derived in PQCF: traces in d
%% dimensions and reduction to master integrals (comparison/ee/one_loop/weak_zz.erl writes pq_ee_weak_zz_table). Counterterms: pq_ew.
%%   Triangles: s-channel photon and Z to Z Z through fermions, with one or three axial couplings (form_factors/3). The Z's width is
%% neglected in the loops. All poles in d - 4 cancel (poles/3, a test).
-module(pq_ee_weak_zz).
-export([delta/4, helicity_deltas/2, relative/4, poles/3, triangles/3, form_factors/3, integral/2]).

-import(pq_eps, [coefficient/4, li2/1, from/2, plus/2, times/2, inverse/1]).

-define(PI, 3.141592653589793).
-define(Q, 16777216).                                                   % s, t and z are rounded to 1/Q, in units of the boson's mass squared

%% the correction in per cent of the Born cross section over all angles; options: parameters (those of pq_ew), scheme (alpha0, the
%% default, or gmu: the Born cross section and the loops with alpha(G_mu)), gmu (GeV^-2)
-spec delta(z_z, number(), {number(), number()}, map()) -> float().
delta(z_z, E, {P1, P2}, Opts) when abs(P1) =< 1, abs(P2) =< 1, P1 * P2 < 1 ->
    #{'-+' := Dl, '+-' := Dr} = helicity_deltas(E, Opts), {Gl, Gr, _} = pq_ee_born:couplings(parameters(Opts)),
    L = (1 - P1) * (1 + P2) * math:pow(Gl, 4), R = (1 + P1) * (1 - P2) * math:pow(Gr, 4),
    (L * Dl + R * Dr) / (L + R).

%% for an electron of helicity - or +, per cent
-spec helicity_deltas(number(), map()) -> #{'-+' := float(), '+-' := float()}.
helicity_deltas(E, Opts) ->
    #{alpha := Al, mw := Mw, mz := Mz} = P = parameters(Opts), E > 2 * Mz orelse error({pq_ee_weak_zz, {below_threshold, E}}),
    Model = pq_ew:model(P), Ct = pq_ew:counterterms(Model), S = E * E / (Mw * Mw), Z = maps:get(z, Model),
    {A, Shift} = case maps:get(scheme, Opts, alpha0) of
                     alpha0 -> {Al, 0};
                     gmu -> {pq_ee_born:alpha_gmu(maps:get(gmu, Opts, 1.1663787e-5), P), element(2, pq_ew:delta_r(Model))}
                 end,
    % t = -(s - 2 z)(1 - tanh y)/2, dt ~ t u dy, which follows the peaks in 1/t and 1/u; even in y
    N = 16, D = S - 2 * Z, Y = math:atanh(S * math:sqrt(1 - 4 * Z / S) / D),
    F = triangle_factors(S, Model),
    {B, L, R} =
        lists:foldl(fun(I, {A0, A1, A2}) ->
                            T = -D * (1 - math:tanh(I * Y / N)) / 2, U = -D - T,
                            W = T * U * shape(S, T, U, Z) * (if I =:= 0; I =:= N -> 1; true -> 2 + 2 * (I rem 2) end),
                            {Dl, Dr} = relative(S, T, Model, Ct, F), {A0 + W, A1 + W * Dl, A2 + W * Dr}
                    end, {0, 0, 0}, lists:seq(0, N)),
    K = 100 * A / (4 * ?PI), #{'-+' => K * (L / B - 2 * Shift), '+-' => K * (R / B - 2 * Shift)}.

parameters(Opts) -> maps:merge(pq_ew:parameters(), maps:get(parameters, Opts, #{})).

%% the Born cross section's dependence on the angle
shape(S, T, U, Z) -> T / U + U / T + 4 * Z * S / (T * U) - Z * Z * (1 / (T * T) + 1 / (U * U)).

%% the corrections {left, right} at s and t in units of mW^2, without alpha/(4 pi)
-spec relative(float(), float(), pq_ew:model(), map()) -> {float(), float()}.
relative(S, T, Model, Ct) -> relative(S, T, Model, Ct, triangle_factors(S, Model)).

relative(S, T, Model, Ct, F) ->
    {L, R} = expansions(S, T, Model, Ct), {Tl, Tr} = triangles(S, T, Model, F), {lists:nth(3, L) + Tl, lists:nth(3, R) + Tr}.

%% the coefficients of 1/eps^2 and 1/eps that must vanish, for the two helicities
-spec poles(float(), float(), pq_ew:model()) -> [float()].
poles(S, T, Model) -> {[A, B | _], [C, D | _]} = expansions(S, T, Model, pq_ew:counterterms(Model)), [A, B, C, D].

expansions(S, T, #{sw := Sw, cw := Cw, z := Z, h := H} = Model, #{ze := Ze, az := Az, zz := Zz, gm := Dm, gp := Dp}) ->
    {Gm, Gp} = pq_ew:couplings(-1, -0.5, Model), {Gn, _} = pq_ew:couplings(0, 0.5, Model), Nu = Gn / Gm, Ww = -Cw / Sw / Gm, Go = Sw / Cw / Gm,
    Wave = times({0, [2.0]}, times(times({0, [-4.0, 8.0, -4.0]}, inverse({0, [4.0, -2.0]})), pq_ee_weak_gz:tadpole())),
    Add = fun(L) -> lists:foldl(fun plus_/2, {-2, []}, L) end,
    Vz = Add([Wave | [loops(G, S / Z, T / Z, 1.0) || G <- [ns, nv, nb]]]),
    Vh = times({0, [1 / (Sw * Sw * Cw * Cw)]}, loops(h, S / Z, T / Z, H / Z)),
    W = Add([Wave | [times({0, [K]}, loops(G, S, T, Z))
                     || {G, K} <- [{ns, 1.0}, {nv, Nu}, {nb, Nu * Nu}, {wv, Ww}, {wb, Ww * Ww}, {g, Go * Go}, {m, Ww * Nu}]]]),
    Counter = fun(G, Dg) ->
                      F = fun(I) -> [A, B, C, D] = [element(I, X) || X <- [Ze, Zz, Az, Dg]], 4 * A + 2 * B + 2 * C / G + 4 * D / G end,
                      {-1, [F(1), F(2)]}
              end,
    Fin = fun(L) -> lists:sublist(from(-2, Add(L)), 3) end,
    {Fin([Counter(Gm, Dm), times({0, [Gm * Gm]}, Vz), Vh, times({0, [1 / (2 * Sw * Sw)]}, W)]), Fin([Counter(Gp, Dp), times({0, [Gp * Gp]}, Vz), Vh])}.

plus_(A, B) -> plus(A, B).

%% the fermion triangles' part {left, right}: the amplitude is a form factor times eps(mu nu alpha beta) (k1 - k2)_beta
-spec triangles(float(), float(), pq_ew:model()) -> {float(), float()}.
triangles(S, T, Model) -> triangles(S, T, Model, triangle_factors(S, Model)).

triangles(S, T, #{z := Z} = Model, {Photon, Zed}) ->
    U = 2 * Z - S - T, {Gm, Gp} = pq_ew:couplings(-1, -0.5, Model),
    I = ((S + 2 * Z) * T * U - Z * (S - Z) * (S - 2 * Z)) / (T * U) / (4 * shape(S, T, U, Z)),
    F = fun(G) -> 2 * I * (Photon / (S * G * G) + Zed / ((S - Z) * G)) end,
    {-F(Gm), F(Gp)}.

%% summed over the fermions, for the photon and the Z in the s-channel
triangle_factors(S, #{z := Z, fermions := Fs} = Model) ->
    L = [begin
             {Gm, Gp} = pq_ew:couplings(Q, I3, Model), V = (Gp + Gm) / 2, A = (Gp - Gm) / 2, {F1, F2, F3} = form_factors(S, Z, M),
             {-N * Q * V * A * F2, N * (A * V * V * (F1 + F2) + A * A * A * F3)}
         end || {N, Q, I3, M} <- Fs],
    {lists:sum([X || {X, _} <- L]), lists:sum([X || {_, X} <- L])}.

%% the axial coupling in the s-channel, on an outer Z (the sum of both), and on all three; up to a constant whose sum over a family
%% vanishes. The rational coefficients were found from explicit traces for heavy fermions; the tests repeat them
-spec form_factors(float(), float(), float()) -> {float(), float(), float()}.
form_factors(S, Z, M) ->
    E = S - 4 * Z, B = if M == 0 -> math:log(Z / S); true -> pq_ew:b0(S, M, M) - pq_ew:b0(Z, M, M) end, C = integral(three_equal, {S, Z, M}),
    Fs = -32 * Z / E, Fx = -32 * (S - 2 * Z) / E, Core = Fs * ((S + 2 * Z) * B + 2 * Z * (S - Z) * C) / E, K = 1 + 2 * M * C,
    {Fs * K + Core, Fx * K + 2 * Core, (Fs + Fx) * (1 / 3 + 2 * M * C) + Core - 128 * M / E * B}.

%% 2 Re (one loop x Born) / Born^2 of one table, both orders of the bosons
loops(G, S0, T0, Z0) ->
    [S, T, Z] = [round(X * ?Q) || X <- [S0, T0, Z0]], U = 2 * (if G =:= h -> ?Q; true -> Z end) - S - T,
    T < 0 andalso U < 0 orelse error({pq_ee_weak_zz, {not_physical, S0, T0}}),
    [{born, N, D} | Rows] = pq_ee_weak_zz_table:table(G),
    F = fun(X, Y) ->
                Inv = {S / ?Q, X / ?Q, Y / ?Q, Z / ?Q},
                lists:foldl(fun({I, A, C}, Acc) -> plus(Acc, times(coefficient(A, C, [S, X, Z], ?Q), master(kind(G), I, Inv))) end, {-2, []}, Rows)
        end,
    times({0, [2.0]}, times(plus(F(T, U), F(U, T)), inverse(coefficient(N, D, [S, T, Z], ?Q)))).

kind(G) when G =:= ns; G =:= nv; G =:= nb -> n;
kind(G) when G =:= wv; G =:= wb; G =:= g -> w;
kind(G) -> G.

master(n, {1, 0, 0, 0}, _) -> pq_ee_weak_gz:tadpole();
master(n, {1, 0, 1, 0}, {_, T, _, _}) -> pq_ee_weak_gz:bubble_t(T);
master(n, {0, 1, 1, 0}, {_, _, _, Z}) -> pq_ee_weak_gz:massless(Z);
master(n, {0, 1, 0, 1}, {S, _, _, _}) -> pq_ee_weak_gz:massless(S);
master(n, {1, 1, 1, 0}, {_, T, _, Z}) -> {0, [pq_ee_weak_gz:integral(massive_z, {T, Z})]};
master(n, {1, 1, 0, 1}, {S, _, _, _}) -> {0, [(?PI * ?PI / 6 - li2(1 + S)) / S]};
master(n, {0, 1, 1, 1}, {S, _, _, Z}) -> {0, [integral(three_equal, {S, Z, 0.0})]};
master(n, {1, 1, 1, 1}, {S, T, _, Z}) -> {0, [integral(box_n, {S, T, Z})]};
master(m, I, _) when I =:= {0, 0, 1, 0}; I =:= {0, 0, 0, 1} -> pq_ee_weak_gz:tadpole();
master(m, {1, 1, 0, 0}, {_, _, _, Z}) -> pq_ee_weak_gz:massless(Z);
master(m, {1, 0, 1, 0}, {_, T, _, _}) -> pq_ee_weak_gz:bubble_t(T);
master(m, {0, 1, 0, 1}, {_, _, U, _}) -> pq_ee_weak_gz:bubble_t(U);
master(m, {0, 0, 1, 1}, {_, _, _, Z}) -> {-1, [1.0, pq_ew:b0(Z, 1.0, 1.0)]};
master(m, {1, 1, 1, 0}, {_, T, _, Z}) -> {0, [pq_ee_weak_gz:integral(massive_z, {T, Z})]};
master(m, {1, 1, 0, 1}, {_, _, U, Z}) -> {0, [pq_ee_weak_gz:integral(massive_z, {U, Z})]};
master(m, {1, 0, 1, 1}, {_, T, _, Z}) -> {0, [integral(vertex, {T, Z, 1.0})]};
master(m, {0, 1, 1, 1}, {_, _, U, Z}) -> {0, [integral(vertex, {U, Z, 1.0})]};
master(m, {1, 1, 1, 1}, {_, T, U, Z}) -> {0, [integral(box_m, {T, U, Z, Z})]};
master(h, I, {S, T, U, H}) -> massive(I, S, T, U, 1.0, H);
master(w, I, {S, T, U, Z}) -> massive(I, S, T, U, Z, 1.0).

massive({0, 1, 0, 0}, _, _, _, _, _) -> pq_ee_weak_gz:tadpole();
massive({1, 0, 1, 0}, _, T, _, _, _) -> pq_ee_weak_gz:bubble_t(T);
massive({0, 1, 1, 0}, _, _, _, Z, _) -> {-1, [1.0, pq_ew:b0(Z, 1.0, 1.0)]};
massive({0, 1, 0, 1}, S, _, _, _, _) -> {-1, [1.0, pq_ew:b0(S, 1.0, 1.0)]};
massive({1, 1, 1, 0}, _, T, _, Z, H) -> {0, [integral(vertex, {T, Z, H})]};
massive({1, 1, 0, 1}, S, _, _, _, _) -> {0, [2 * pq_ew:c0(S) / S]};
massive({0, 1, 1, 1}, S, _, _, Z, H) -> {0, [integral(three, {S, Z, H})]};
massive({1, 1, 1, 1}, S, T, _, Z, H) -> {0, [integral(box_w, {S, T, Z, H})]}.

%% finite integrals left as one Feynman parameter, real parts. Squared masses of the lines, in units of the inner boson's:
%%   vertex 0, 1, h with the legs 0, z, t;   three 1, h, 1 and three_equal m, m, m with the legs z, z, s;
%%   box_w 0, 1, h, 1, box_n 1, 0, 0, 0 with the legs 0, z, z, 0;   box_m 0, 0, 1, 1 with the legs y (between the massless lines), 0, z, 0
-spec integral(vertex | three | three_equal | box_w | box_n | box_m, tuple()) -> float().
integral(vertex, {T, Z, H}) ->
    -pq_ee_weak_gz:tanh_sinh(fun(X) -> M = X + H * (1 - X), B = M - X * (1 - X) * Z, log_ratio((M - (1 - X) * T) / B) / B end, 0.0, 1.0);
integral(three, {S, Z, H}) -> -over_y(S, Z, H, fun(_) -> 1 end);
integral(box_w, {S, T, Z, H}) -> over_y(S, Z, H, fun(Y) -> 1 / (Y + (1 - Y) * (H - T)) end);
integral(three_equal, {S, Z, M}) when M == 0 -> 2 * pq_ee_weak_gz:tanh_sinh(fun(X) -> log_ratio(X * (1 - X) * S / Z) / Z end, 0.0, 0.5);
integral(three_equal, {S, Z, M}) ->
    % the ends of the region with a negative denominator, and the threshold in s
    Cut = if Z > 4 * M -> [(1 + Sg * math:sqrt(1 - 4 * M / Z)) / 2 || Sg <- [1, -1]]; true -> [] end,
    -pieces(fun(Y) -> Y * inner(M - Y * (1 - Y) * Z, S * Y * Y) end, breaks(Cut ++ roots(Z - S / 4, -Z, M)));
integral(box_m, {T, U, Y, Z}) when Y > 0 ->
    pq_ee_weak_gz:tanh_sinh(fun(X) -> P = (1 - X * T) * (1 - (1 - X) * U), W = Y * (1 - X * (1 - X) * Z), math:log(P / W) / (P + W) end, 0.0, 1.0);
integral(box_m, {T, U, Y, Z}) ->
    pq_ee_weak_gz:tanh_sinh(fun(X) -> P = (1 - X * T) * (1 - (1 - X) * U), W = -Y * (1 - X * (1 - X) * Z), log_ratio(P / W) / W end, 0.0, 1.0);
integral(box_n, {S, T, Z}) ->
    % int_0^inf y dy J(1 + y, s y^2) / (1 - t - z y): the principal value at y0, and the product of the two imaginary parts there
    G = fun(Y) -> Y * inner(1 + Y, S * Y * Y) end, Y0 = (1 - T) / Z, Yt = 2 * (1 + math:sqrt(1 + S)) / S, G0 = G(Y0), F = fun(Y) -> G(Y) / (Z * (Y0 - Y)) end,
    Near = pieces(fun(Y) -> D = Z * (Y0 - Y), if abs(D) < 1.0e-13 -> 0.0; true -> (G(Y) - G0) / D end end, lists:usort([0.0, Y0, 2 * Y0] ++ [Yt || Yt < 2 * Y0])),
    Top = max(2 * Y0, Yt), Middle = if Yt > 2 * Y0 -> pq_ee_weak_gz:tanh_sinh(F, 2 * Y0, Yt); true -> 0.0 end,
    Far = pq_ee_weak_gz:tanh_sinh(fun(V) -> F(1 / V) / (V * V) end, 0.0, 1 / Top), R = 1 - 4 * (1 + Y0) / (S * Y0 * Y0),
    Near + Middle + Far - (if R > 0 -> 2 * ?PI * ?PI / (Z * S * Y0 * math:sqrt(R)); true -> 0.0 end).

%% log x / (x - 1)
log_ratio(X) when abs(X - 1) < 1.0e-8 -> 1 - (X - 1) / 2;
log_ratio(X) -> math:log(X) / (X - 1).

%% int_0^1 dy y J W(y), y the sum of the parameters of the lines around s, one line of mass h between the legs z
over_y(S, Z, H, W) ->
    pieces(fun(Y) -> X = 1 - Y, Y * inner(Y + H * X - Y * X * Z, S * Y * Y) * W(Y) end, breaks(roots(Z - S / 4, 1 - H - Z, H))).

%% J(b, q) = int_0^1 dx / (b - q x (1 - x)), real part; with 1 - beta = (4 b / q) / (1 + beta)
inner(B, Q) ->
    X = 4 * B / Q, R = 1 - X,
    if R > 1.0e-15 -> Be = math:sqrt(R), 2 / (Q * Be) * math:log(max(1.0e-300, abs(X)) / ((1 + Be) * (1 + Be)));
       true -> Be = math:sqrt(max(1.0e-15, -R)), 4 / (Q * Be) * math:atan(1 / Be) end.

roots(A, B, C) -> D = B * B - 4 * A * C, if D > 0, abs(A) > 1.0e-12 -> [(-B + Sg * math:sqrt(D)) / (2 * A) || Sg <- [1, -1]]; true -> [] end.

breaks(L) -> lists:usort([0.0, 1.0] ++ [Y || Y <- L, Y > 1.0e-9, Y < 1 - 1.0e-9]).

pieces(F, [A, B | L]) -> pq_ee_weak_gz:tanh_sinh(F, A, B) + pieces(F, [B | L]);
pieces(_, [_]) -> 0.0.
