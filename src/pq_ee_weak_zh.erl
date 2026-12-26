%% Weak corrections of order alpha to e- e+ -> Z H with polarised beams, on-shell scheme with alpha(0) (or G_mu): everything of order
%% alpha but the initial electrons' photon (pq_ee_qed, higgs_z). For the electron's coupling g, relative to the Born cross section,
%%   delta = alpha/(4 pi) 2 Re(T1 + boxes + T2 X),
%% T1 and T2 the form factors g(al, nu) and k1_al q_nu of the s-channel boson's vertex with Z and H, X the angular function of T2.
%%   T1: the vertices photon -> Z H and Z -> Z H with bosons, ghosts and fermions, the Z's self-energy and its mixing with the photon,
%% the electron's vertex and wave function, the counterterms of pq_ew and the Higgs boson's field renormalisation (delta_zh/1).
%%   All loops are derived in PQCF: the bosonic vertices from an enumeration of the diagrams, traces in d dimensions, reduction to
%% master integrals (comparison/ee/one_loop/weak_zh.erl writes pq_ee_weak_zh_table). Widths are neglected in the loops; mH < 2 mW.
%% All poles in d - 4 cancel (poles/3, a test), and the photon's vertex is transverse at s = 0 (form_factors/3, a test).
-module(pq_ee_weak_zh).
-export([delta/4, helicity_deltas/2, relative/3, poles/3, form_factors/3, delta_zh/1, integral/2]).

-import(pq_eps, [coefficient/4, li2/1, from/2, plus/2, times/2, inverse/1]).

-define(PI, 3.141592653589793).
-define(Q, 16777216).                                                   % s, t, z, h are rounded to 1/Q, in units of the boson's mass squared
-define(LIGHT, 1.0e-4).                                                 % lighter fermions (m^2/mW^2) do not couple to H in the vertices

%% the correction in per cent of the Born cross section over all angles; options: parameters (those of pq_ew), scheme (alpha0, the
%% default, or gmu: the Born cross section and the loops with alpha(G_mu)), gmu (GeV^-2)
-spec delta(higgs_z, number(), {number(), number()}, map()) -> float().
delta(higgs_z, E, {P1, P2}, Opts) when abs(P1) =< 1, abs(P2) =< 1, P1 * P2 < 1 ->
    #{'-+' := Dl, '+-' := Dr} = helicity_deltas(E, Opts), {Gl, Gr, _} = pq_ee_born:couplings(parameters(Opts)),
    L = (1 - P1) * (1 + P2) * Gl * Gl, R = (1 + P1) * (1 - P2) * Gr * Gr,
    (L * Dl + R * Dr) / (L + R).

%% for an electron of helicity - or +, per cent
-spec helicity_deltas(number(), map()) -> #{'-+' := float(), '+-' := float()}.
helicity_deltas(E, Opts) ->
    #{alpha := Al, mw := Mw, mz := Mz, mh := Mh} = P = parameters(Opts), E > Mz + Mh orelse error({pq_ee_weak_zh, {below_threshold, E}}),
    Mh < 2 * Mw orelse error({pq_ee_weak_zh, {higgs_mass, Mh}}), E > 2 * Mw orelse error({pq_ee_weak_zh, {below_threshold, E}}),
    #{z := Z, h := H} = Model = pq_ew:model(P), S = E * E / (Mw * Mw), Sc = s_channel(S, Model),
    {A, Shift} = case maps:get(scheme, Opts, alpha0) of
                     alpha0 -> {Al, 0};
                     gmu -> {pq_ee_born:alpha_gmu(maps:get(gmu, Opts, 1.1663787e-5), P), element(2, pq_ew:delta_r(Model))}
                 end,
    % t = -(D/2)(1 - tanh y) for D = s - z - h, which follows the logarithms of t and u; even in y
    N = 32, D = S - Z - H, Y = math:atanh(math:sqrt(D * D - 4 * Z * H) / D),
    {B, L, R} =
        lists:foldl(fun(I, {A0, A1, A2}) ->
                            Th = math:tanh(I * Y / N), T = -D * (1 - Th) / 2, {Born, _} = angular(S, T, Z, H),
                            W = Born * (1 - Th * Th) * (if I =:= 0; I =:= N -> 1; true -> 2 + 2 * (I rem 2) end),
                            {Dl, Dr} = finite(S, T, Model, Sc), {A0 + W, A1 + W * Dl, A2 + W * Dr}
                    end, {0, 0, 0}, lists:seq(0, N)),
    K = 100 * A / (4 * ?PI), #{'-+' => K * (L / B - 2 * Shift), '+-' => K * (R / B - 2 * Shift)}.

parameters(Opts) -> maps:merge(pq_ew:parameters(), maps:get(parameters, Opts, #{})).

%% the Born amplitude squared, and its product with that of T2
angular(S, T, Z, H) -> U = Z + H - S - T, X = (S + Z - H) / 2, Y = (Z - T) * (Z - U), {S / 2 + Y / (2 * Z), X * (Y - S * Z) / (2 * Z)}.

%% the corrections {left, right} at s and t in units of mW^2, without alpha/(4 pi)
-spec relative(float(), float(), pq_ew:model()) -> {float(), float()}.
relative(S, T, Model) -> finite(S, T, Model, s_channel(S, Model)).

finite(S, T, Model, Sc) -> {L, R} = expansions(S, T, Model, Sc), {lists:nth(3, L), lists:nth(3, R)}.

%% the coefficients of 1/eps^2 and 1/eps that must vanish, for the two helicities
-spec poles(float(), float(), pq_ew:model()) -> [float()].
poles(S, T, Model) -> {[A, B | _], [C, D | _]} = expansions(S, T, Model, s_channel(S, Model)), [A, B, C, D].

expansions(S, T, #{z := Z, h := H} = Model, {{L1, L2}, {R1, R2}}) ->
    {B, X} = angular(S, T, Z, H), {Bl, Br} = boxes(S, T, Model), F = fun(T1, T2, Bx) -> lists:sublist(from(-2, sum([T1, Bx, scale(X / B, T2)])), 3) end,
    {F(L1, L2, Bl), F(R1, R2, Br)}.

%% {T1, T2} for the two helicities, relative to the Born amplitude, twice the real part
s_channel(S, #{sw := Sw, cw := Cw, z := Z, h := H, fermions := Fs} = Model) ->
    Ct = pq_ew:counterterms(Model), S2 = Sw * Sw, C2 = Cw * Cw, K = fun(X) -> {-1, tuple_to_list(maps:get(X, Ct))} end, Pair = fun(P) -> {-1, tuple_to_list(P)} end,
    {Gm, Gp} = pq_ew:couplings(-1, -0.5, Model), {Gn, _} = pq_ew:couplings(0, 0.5, Model),
    {A1, A2} = form_factors(a, S, Model), {Z1, Z2} = form_factors(z, S, Model),
    Heavy = [{fermion(S, Z, H, M), -N * M / Z, Q, (Gl + Gr) / 2, (Gr - Gl) / 2} || {N, Q, I3, M} <- Fs, M > ?LIGHT, {Gl, Gr} <- [pq_ew:couplings(Q, I3, Model)]],
    Fa = fun(I) -> sum([scale(-C * Q * V, element(I, Fv)) || {{Fv, _}, C, Q, V, _} <- Heavy]) end,
    Fz = fun(I) -> sum(lists:append([[scale(C * V * V, element(I, Fv)), scale(C * A * A, element(I, Fx))] || {{Fv, Fx}, C, _, V, A} <- Heavy])) end,
    Zz = sum([Pair(pq_ew:self_energy(zz, S, Model)), scale(-Z, K(mz)), scale(S - Z, K(zz))]),
    Az = sum([Pair(pq_ew:self_energy(az, S, Model)), scale(S / 2, K(az)), scale((S - Z) / 2, K(za))]),
    Hzz = sum([K(ze), scale((2 * S2 - C2) / C2, K(s)), scale(0.5, K(mw)), scale(0.5, Pair(delta_zh(Model))), K(zz), Z1, Fz(1)]),
    Hza = sum([scale(Cw / Sw, A1), scale(0.5, K(za)), Fa(1)]), Wave = wave(),
    F = fun(G, Dg, W) ->
                E = plus(scale(G * G, plus(over_born(va, S / Z, -1.0, 1.0, H / Z), Wave)), W), Mix = (S - Z) / (G * S),
                {scale(2, sum([K(ze), scale(1 / G, K(Dg)), scale(0.5, K(zz)), scale(0.5 / G, K(az)), E, Hzz, scale(-1 / (S - Z), Zz), scale(-1 / (G * S), Az), scale(Mix, Hza)])),
                 scale(2, sum([Z2, Fz(2), scale(Mix, plus(scale(Cw / Sw, A2), Fa(2)))]))}
        end,
    {F(Gm, gm, scale(1 / (2 * S2), sum([Wave, scale(Gn / Gm, over_born(va, S, -1.0, Z, H)), scale(-Cw / Sw / Gm, over_born(vb, S, -1.0, Z, H))]))),
     F(Gp, gp, {-2, []})}.

%% the electron's wave function, -(d - 2)^2/d A0
wave() -> times(times({0, [-4.0, 8.0, -4.0]}, inverse({0, [4.0, -2.0]})), pq_ee_weak_gz:tadpole()).

boxes(S, T, #{sw := Sw, cw := Cw, z := Z, h := H} = Model) ->
    {Gm, Gp} = pq_ew:couplings(-1, -0.5, Model), {Gn, _} = pq_ew:couplings(0, 0.5, Model), U = Z + H - S - T, C2 = Cw * Cw,
    % with the inner boson of squared mass M; the other order of Z and H is the same function at u
    One = fun(G, M) -> over_born(G, S / M, T / M, Z / M, H / M) end, Two = fun(G, M) -> plus(One(G, M), over_born(G, S / M, U / M, Z / M, H / M)) end,
    Zed = scale(2 * (S - Z) / Z, plus(One(b3, Z), Two(b4, Z))),
    W = scale((S - Z) / (Sw * Sw), sum([scale(-C2 * Cw / Sw / Gm, Two(b1, 1.0)), scale(Sw * Cw / (2 * Gm), Two(b2, 1.0)), scale(C2 * Gn / Gm, One(b3, 1.0)), scale(C2, Two(b4, 1.0))])),
    {plus(scale(Gm * Gm, Zed), W), scale(Gp * Gp, Zed)}.

%% {T1, T2} of the vertex photon (over cw/sw) or Z -> Z H with bosons and ghosts, relative to the Born vertex
-spec form_factors(a | z, float(), pq_ew:model()) -> {pq_eps:series(), pq_eps:series()}.
form_factors(V, S0, #{z := Z0, h := H0}) ->
    Ps = [round(X * ?Q) || X <- [S0, Z0, H0]], [S, Z, H] = [X / ?Q || X <- Ps], M = fun(w) -> 1.0; (z) -> Z; (h) -> H end,
    project([{Pr, vertex_rows(Rows, Ps ++ [0], {S, Z, H, M(A), M(B), M(C)})} || {{A, B, C}, Pr, Rows} <- pq_ee_weak_zh_table:table(V)], S, Z, H).

%% a fermion loop with two vector couplings, and with two axial ones, over the squared mass
fermion(S0, Z0, H0, M0) ->
    Ps = [round(X * ?Q) || X <- [S0, Z0, H0, M0]], [S, Z, H, M] = [X / ?Q || X <- Ps],
    F = fun(G) -> project([{Pr, vertex_rows(Rows, Ps, {S, Z, H, M, M, M})} || {_, Pr, Rows} <- pq_ee_weak_zh_table:table(G)], S, Z, H) end, {F(fv), F(fa)}.

vertex_rows(Rows, Ps, X) -> sum([times(coefficient(N, D, Ps, ?Q), vertex_master(I, X)) || {I, N, D} <- Rows]).

vertex_master({1, 0, 0}, {_, _, _, A, _, _}) -> tadpole(A);
vertex_master({0, 1, 0}, {_, _, _, _, B, _}) -> tadpole(B);
vertex_master({0, 0, 1}, {_, _, _, _, _, C}) -> tadpole(C);
vertex_master({1, 1, 0}, {S, _, _, A, B, _}) -> bubble(S, A, B);
vertex_master({0, 1, 1}, {_, Z, _, _, B, C}) -> bubble(Z, B, C);
vertex_master({1, 0, 1}, {_, _, H, A, _, C}) -> bubble(H, A, C);
vertex_master({1, 1, 1}, X) -> {0, [integral(triangle, X)]}.

%% from g(al, nu), k1_al q_nu, q_al q_nu, k1_al k1_nu, q_al k1_nu times the vertex, with both bosons' indices transverse
project(L, S, Z, H) ->
    G = fun(K) -> sum([X || {K1, X} <- L, K1 =:= K]) end, X = (S + Z - H) / 2, R = X * X / (S * Z), O = 1 - R,
    X1 = sum([G(gg), scale(-1 / S, G(qq)), scale(-1 / Z, G(kk)), scale(X / S / Z, G(qk))]),
    X2 = sum([G(kq), scale(-X / Z, G(kk)), scale(-X / S, G(qq)), scale(R, G(qk))]),
    Det = inverse({0, [2 * O * O * S * Z, -2 * O * O * S * Z]}),
    {times(Det, plus(scale(S * Z * O * O, X1), scale(X * O, X2))), times(Det, plus(times({0, [2 + R, -2.0]}, X2), scale(X * O, X1)))}.

%% one of the electron's diagrams times the Born amplitude over the latter squared
over_born(G, S0, T0, Z0, H0) ->
    Ps = [round(X * ?Q) || X <- [S0, T0, Z0, H0]], [S, T, Z, H] = [X / ?Q || X <- Ps], X = {S, T, Z + H - S - T, Z, H},
    [{born, N, D} | Rows] = pq_ee_weak_zh_table:table(G),
    times(sum([times(coefficient(A, B, Ps, ?Q), master(G, I, X)) || {I, A, B} <- Rows]), inverse(coefficient(N, D, Ps, ?Q))).

master(va, {1, 0, 0, 0}, _) -> pq_ee_weak_gz:tadpole();
master(va, {0, 1, 1, 0}, {S, _, _, _, _}) -> pq_ee_weak_gz:massless(S);
master(va, {1, 1, 1, 0}, {S, _, _, _, _}) -> {0, [(?PI * ?PI / 6 - li2(1 + S)) / S]};
master(b3, {1, 1, 0, 0}, {_, _, _, Z, _}) -> pq_ee_weak_gz:massless(Z);
master(b3, {0, 0, 1, 1}, {_, _, _, _, H}) -> bubble(H, 1.0, 1.0);
master(b3, {1, 0, 0, 1}, {_, _, U, _, _}) -> pq_ee_weak_gz:bubble_t(U);
master(b3, {0, 1, 1, 0}, {_, T, _, _, _}) -> pq_ee_weak_gz:bubble_t(T);
master(b3, {1, 1, 0, 1}, {_, _, U, Z, _}) -> {0, [pq_ee_weak_gz:integral(massive_z, {U, Z})]};
master(b3, {1, 1, 1, 0}, {_, T, _, Z, _}) -> {0, [pq_ee_weak_gz:integral(massive_z, {T, Z})]};
master(b3, {1, 0, 1, 1}, {_, _, U, _, H}) -> {0, [pq_ee_weak_zz:integral(vertex, {U, H, 1.0})]};
master(b3, {0, 1, 1, 1}, {_, T, _, _, H}) -> {0, [pq_ee_weak_zz:integral(vertex, {T, H, 1.0})]};
master(b3, {1, 1, 1, 1}, {_, T, U, Z, H}) -> {0, [pq_ee_weak_zz:integral(box_m, {T, U, Z, H})]};
master(_, {0, 1, 0, 0}, _) -> pq_ee_weak_gz:tadpole();
master(_, {1, 0, 1, 0}, {_, T, _, _, _}) -> pq_ee_weak_gz:bubble_t(T);
master(_, {0, 1, 1, 0}, {_, _, _, Z, _}) -> bubble(Z, 1.0, 1.0);
master(_, {0, 0, 1, 1}, {_, _, _, _, H}) -> bubble(H, 1.0, 1.0);
master(_, {0, 1, 0, 1}, {S, _, _, _, _}) -> bubble(S, 1.0, 1.0);
master(_, {1, 1, 1, 0}, {_, T, _, Z, _}) -> {0, [pq_ee_weak_zz:integral(vertex, {T, Z, 1.0})]};
master(_, {1, 0, 1, 1}, {_, T, _, _, H}) -> {0, [pq_ee_weak_zz:integral(vertex, {T, H, 1.0})]};
master(_, {1, 1, 0, 1}, {S, _, _, _, _}) -> {0, [2 * pq_ew:c0(S) / S]};
master(_, {0, 1, 1, 1}, {S, _, _, Z, H}) -> {0, [integral(triangle, {S, Z, H, 1.0, 1.0, 1.0})]};
master(_, {1, 1, 1, 1}, {S, T, _, Z, H}) -> {0, [integral(box, {S, T, Z, H})]}.

tadpole(M) -> {-1, [M, M * (1 - math:log(M))]}.
bubble(K, A, B) -> {-1, [1.0, pq_ew:b0(K, A, B)]}.
scale(K, X) -> times({0, [K]}, X).
sum(L) -> lists:foldl(fun(X, A) -> plus(X, A) end, {-2, []}, L).

%% the Higgs boson's field renormalisation {pole, finite part}, from its self-energy (arXiv:0709.1075, appendix B) without the constants
-spec delta_zh(pq_ew:model()) -> {float(), float()}.
delta_zh(#{h := H} = Model) ->
    E = 1.0e-4 * H, {P1, F1} = self_energy(H + E, Model), {P2, F2} = self_energy(H - E, Model), {-(P1 - P2) / (2 * E), -(F1 - F2) / (2 * E)}.

self_energy(K, #{sw := Sw, cw := Cw, z := Z, h := H, fermions := Fs}) ->
    S2 = Sw * Sw,
    L = [{N * M / (2 * S2) * (4 * M - K), M} || {N, _, _, M} <- Fs, M > 0]
        ++ [{-(6 - 2 * K + H * H / 2) / (2 * S2), 1.0}, {-(6 * Z - 2 * K + H * H / (2 * Z)) / (4 * S2 * Cw * Cw), Z}, {-9 * H * H / (8 * S2), H}],
    {-lists:sum([A || {A, _} <- L]), -lists:sum([A * pq_ew:b0(K, M, M) || {A, M} <- L])}.

%% finite integrals left as one Feynman parameter, real parts, s > 4 and z, h below the threshold of the lines beside them:
%%   triangle: lines of squared masses m1, m2, m3 with the legs s (between 1 and 2), z (2, 3), h (3, 1);
%%   box: lines of masses 0, 1, 1, 1 with the legs 0, z, h, 0
-spec integral(triangle | box, tuple()) -> float().
integral(triangle, {S, Z, H, M1, M2, M3}) ->
    -inner(S, fun(Y) -> M1 - M2 - (1 - Y) * S - Y * (H - Z) end, fun(Y) -> Y * M3 + (1 - Y) * M2 - Y * (1 - Y) * Z end, fun(_) -> 1 end);
integral(box, {S, T, Z, H}) ->
    inner(S, fun(Y) -> -(1 - Y) * S - Y * (H - Z) end, fun(Y) -> 1 - Y * (1 - Y) * Z end, fun(Y) -> 1 / (1 - Y * T) end).

%% int_0^1 dy W(y) int_0^(1 - y) dx / (s x^2 + e(y) x + c(y)); the discriminant e^2 - 4 s c is quadratic in y, cut at its roots
inner(S, E, C, W) ->
    D = fun(Y) -> E(Y) * E(Y) - 4 * S * C(Y) end, D0 = D(0.0), D1 = D(1.0), A = 2 * (D0 + D1 - 2 * D(0.5)), B = D1 - D0 - A, Ds = B * B - 4 * A * D0,
    Cut = [Y || Ds > 0, abs(A) > 1.0e-12, Sg <- [1, -1], Y <- [(-B + Sg * math:sqrt(Ds)) / (2 * A)], Y > 1.0e-9, Y < 1 - 1.0e-9],
    F = fun(Y) ->
                Dy = D(Y), G0 = E(Y), G1 = 2 * (1 - Y) * S + G0, R = math:sqrt(max(1.0e-15, abs(Dy))),
                (if Dy > 0 -> lg(G1, R) - lg(G0, R); true -> 2 * (math:atan(G1 / R) - math:atan(G0 / R)) end) / R * W(Y)
        end,
    pieces(F, lists:usort([0.0, 1.0] ++ Cut)).

lg(G, R) -> math:log(max(1.0e-300, abs((G - R) / (G + R)))).

pieces(F, [A, B | L]) -> pq_ee_weak_gz:tanh_sinh(F, A, B) + pieces(F, [B | L]);
pieces(_, [_]) -> 0.0.
