%% Weak corrections of order alpha to e- e+ -> Z H with polarised beams, on-shell scheme with alpha(0) (or G_mu): everything of order
%% alpha but the initial electrons' photon (pq_ee_qed, higgs_z). For the electron's coupling g, relative to the Born cross section,
%%   delta = alpha/(4 pi) 2 Re(T1 + boxes + T2 X),
%% T1 and T2 the form factors g(al, nu) and k1_al q_nu of the s-channel boson's vertex with Z and H, X the angular function of T2.
%%   T1: the vertices photon -> Z H and Z -> Z H with bosons, ghosts and fermions, the Z's self-energy and its mixing with the photon,
%% the electron's vertex and wave function, the counterterms of pq_ew and the Higgs boson's field renormalisation (delta_zh/1).
%%   All loops are derived in PQCF: the bosonic vertices from an enumeration of the diagrams, traces in d dimensions, reduction to
%% master integrals (comparison/ee/one_loop/weak_zh.erl writes pq_ee_weak_zh_table). Widths are neglected in the loops. Any mass of the
%% Higgs boson: the integrals are pq_zh_int's, which also hold for the crossed process H -> f fbar Z (pq_h_ffz).
%% All poles in d - 4 cancel (poles/3, a test), and the photon's vertex is transverse at s = 0 (form_factors/3, a test).
-module(pq_ee_weak_zh).
-export([delta/4, helicity_deltas/2, relative/3, poles/3, form_factors/3, delta_zh/1, photon/2, angular/4, amplitudes/4, s_channel/2]).

-import(pq_eps, [coefficient/4, li2/1, from/2, plus/2, times/2, inverse/1]).

-define(PI, 3.141592653589793).
-define(LIGHT, 1.0e-4).                                                 % lighter fermions (m^2/mW^2) do not couple to H in the vertices

%% s, t, z, h are rounded to 1/q, in units of the inner boson's mass squared; q is a power of 2
q(S) when S < 1 -> 1 bsl 44;
q(_) -> 1 bsl 24.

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
    #{z := Z, h := H} = Model = pq_ew:model(P), S = E * E / (Mw * Mw), Sc = s_channel(S, Model),
    {A, Shift} = case maps:get(scheme, Opts, alpha0) of
                     alpha0 -> {Al, 0};
                     gmu -> {pq_ee_born:alpha_gmu(maps:get(gmu, Opts, 1.1663787e-5), P), element(2, pq_ew:delta_r(Model))}
                 end,
    % t = -(D/2)(1 - tanh y) for D = s - z - h, which follows the logarithms of t and u; even in y
    N = 32, D = S - Z - H, Y = math:atanh(math:sqrt(D * D - 4 * Z * H) / D),
    {B, L, R} =
        lists:foldl(fun(I, {A0, A1, A2}) ->
                            Th = math:tanh(I * Y / N), T = -D * (1 - Th) / 2, {Born, _, _} = angular(S, T, Z, H),
                            W = Born * (1 - Th * Th) * (if I =:= 0; I =:= N -> 1; true -> 2 + 2 * (I rem 2) end),
                            {Dl, Dr} = finite(S, T, Model, Sc), {A0 + W, A1 + W * Dl, A2 + W * Dr}
                    end, {0, 0, 0}, lists:seq(0, N)),
    K = 100 * A / (4 * ?PI), #{'-+' => K * (L / B - 2 * Shift), '+-' => K * (R / B - 2 * Shift)}.

parameters(Opts) -> maps:merge(pq_ew:parameters(), maps:get(parameters, Opts, #{})).

%% the Born amplitude squared, its product with that of T2, and the latter squared
-spec angular(float(), float(), float(), float()) -> {float(), float(), float()}.
angular(S, T, Z, H) ->
    U = Z + H - S - T, X = (S + Z - H) / 2, Y = (Z - T) * (Z - U), {S / 2 + Y / (2 * Z), X * (Y - S * Z) / (2 * Z), (Y - S * Z) * (X * X - S * Z) / (2 * Z)}.

%% the corrections {left, right} at s and t in units of mW^2, without alpha/(4 pi)
-spec relative(float(), float(), pq_ew:model()) -> {float(), float()}.
relative(S, T, Model) -> finite(S, T, Model, s_channel(S, Model)).

finite(S, T, Model, Sc) -> {L, R} = expansions(S, T, Model, Sc), {lists:nth(3, L), lists:nth(3, R)}.

%% the real parts of the one-loop amplitude over the Born amplitude, without alpha/(4 pi), for the two helicities: {T1, T2, boxes times the Born
%% amplitude, boxes times k1_al q_nu}, the last two over the Born amplitude squared
-type four() :: {float(), float(), float(), float()}.
-spec amplitudes(float(), float(), pq_ew:model(), term()) -> {four(), four()}.
amplitudes(S, T, Model, {{L1, L2}, {R1, R2}}) ->
    {B1, B2} = boxes(S, T, Model, born), {K1, K2} = boxes(S, T, Model, k1),
    F = fun(X) -> lists:nth(3, from(-2, X)) / 2 end,
    {{F(L1), F(L2), F(B1), F(K1)}, {F(R1), F(R2), F(B2), F(K2)}}.

%% the coefficients of 1/eps^2 and 1/eps that must vanish, for the two helicities
-spec poles(float(), float(), pq_ew:model()) -> [float()].
poles(S, T, Model) -> {[A, B | _], [C, D | _]} = expansions(S, T, Model, s_channel(S, Model)), [A, B, C, D].

expansions(S, T, #{z := Z, h := H} = Model, {{L1, L2}, {R1, R2}}) ->
    {B, X, _} = angular(S, T, Z, H), {Bl, Br} = boxes(S, T, Model), F = fun(T1, T2, Bx) -> lists:sublist(from(-2, sum([T1, Bx, scale(X / B, T2)])), 3) end,
    {F(L1, L2, Bl), F(R1, R2, Br)}.

%% {T1, T2} for the two helicities, relative to the Born amplitude, twice the real part, as series in eps
-spec s_channel(float(), pq_ew:model()) -> {{pq_eps:series(), pq_eps:series()}, {pq_eps:series(), pq_eps:series()}}.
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

boxes(S, T, Model) -> boxes(S, T, Model, born).
boxes(S, T, #{sw := Sw, cw := Cw, z := Z, h := H} = Model, With) ->
    {Gm, Gp} = pq_ew:couplings(-1, -0.5, Model), {Gn, _} = pq_ew:couplings(0, 0.5, Model), U = Z + H - S - T, C2 = Cw * Cw,
    % with the inner boson of squared mass M; the other order of Z and H is the same function at u
    At = fun(G, V, M) -> case With of born -> over_born(G, S / M, V / M, Z / M, H / M); k1 -> scale(M, over_born(G, maps:get(G, #{b1 => t1, b2 => t2, b3 => t3, b4 => t4}), S / M, V / M, Z / M, H / M)) end end,
    One = fun(G, M) -> At(G, T, M) end, Two = fun(G, M) -> plus(At(G, T, M), At(G, U, M)) end,
    Zed = scale(2 * (S - Z) / Z, plus(One(b3, Z), Two(b4, Z))),
    W = scale((S - Z) / (Sw * Sw), sum([scale(-C2 * Cw / Sw / Gm, Two(b1, 1.0)), scale(Sw * Cw / (2 * Gm), Two(b2, 1.0)), scale(C2 * Gn / Gm, One(b3, 1.0)), scale(C2, Two(b4, 1.0))])),
    {plus(scale(Gm * Gm, Zed), W), scale(Gp * Gp, Zed)}.

%% {T1, T2} of the vertex photon (over cw/sw) or Z -> Z H with bosons and ghosts, relative to the Born vertex
-spec form_factors(a | z, float(), pq_ew:model()) -> {pq_eps:series(), pq_eps:series()}.
form_factors(V, S0, Model) -> form_factors(V, S0, Model, re).
form_factors(V, S0, #{z := Z0, h := H0}, Part) ->
    Qn = q(S0), Ps = [round(X * Qn) || X <- [S0, Z0, H0]], [S, Z, H] = [X / Qn || X <- Ps], M = fun(w) -> 1.0; (z) -> Z; (h) -> H end,
    project([{Pr, vertex_rows(Rows, Ps ++ [0], Qn, {S, Z, H, M(A), M(B), M(C)}, Part)} || {{A, B, C}, Pr, Rows} <- pq_ee_weak_zh_table:table(V)], S, Z, H).

%% a fermion loop with two vector couplings, and with two axial ones, over the squared mass
fermion(S0, Z0, H0, M0) -> fermion(S0, Z0, H0, M0, re).
fermion(S0, Z0, H0, M0, Part) ->
    Qn = q(S0), Ps = [round(X * Qn) || X <- [S0, Z0, H0, M0]], [S, Z, H, M] = [X / Qn || X <- Ps],
    F = fun(G) -> project([{Pr, vertex_rows(Rows, Ps, Qn, {S, Z, H, M, M, M}, Part)} || {_, Pr, Rows} <- pq_ee_weak_zh_table:table(G)], S, Z, H) end, {F(fv), F(fa)}.

vertex_rows(Rows, Ps, Qn, X, re) -> sum([times(coefficient(N, D, Ps, Qn), vertex_master(I, X)) || {I, N, D} <- Rows]);
vertex_rows(Rows, Ps, Qn, X, im) -> sum([times(coefficient(N, D, Ps, Qn), {0, [vertex_cut(I, X)]}) || {I, N, D} <- Rows]).

vertex_master({1, 0, 0}, {_, _, _, A, _, _}) -> tadpole(A);
vertex_master({0, 1, 0}, {_, _, _, _, B, _}) -> tadpole(B);
vertex_master({0, 0, 1}, {_, _, _, _, _, C}) -> tadpole(C);
vertex_master({1, 1, 0}, {S, _, _, A, B, _}) -> bubble(S, A, B);
vertex_master({0, 1, 1}, {_, Z, _, _, B, C}) -> bubble(Z, B, C);
vertex_master({1, 0, 1}, {_, _, H, A, _, C}) -> bubble(H, A, C);
vertex_master({1, 1, 1}, X) -> {0, [pq_zh_int:triangle(X)]}.
%% their imaginary parts
vertex_cut({1, 1, 0}, {S, _, _, A, B, _}) -> pq_ee_int:cut(S, A, B);
vertex_cut({0, 1, 1}, {_, Z, _, _, B, C}) -> pq_ee_int:cut(Z, B, C);
vertex_cut({1, 0, 1}, {_, _, H, A, _, C}) -> pq_ee_int:cut(H, A, C);
vertex_cut({1, 1, 1}, X) -> pq_zh_int:cut(X);
vertex_cut(_, _) -> 0.0.

%% the exchange of a photon alone, {T1, T2} as {real, imaginary part} relative to the Born amplitude, times the electron's coupling g to the Z:
%% the vertex photon -> Z H and the photon's mixing with the Z. It is as 1 / s, and finite without a counterterm
-spec photon(float(), pq_ew:model()) -> {{float(), float()}, {float(), float()}}.
photon(S, #{sw := Sw, cw := Cw, z := Z, h := H, fermions := Fs} = Model) ->
    Heavy = [{N * M / Z * Q * (Gl + Gr) / 2, M} || {N, Q, I3, M} <- Fs, M > ?LIGHT, {Gl, Gr} <- [pq_ew:couplings(Q, I3, Model)]],
    Part = fun(P) ->
                   {A1, A2} = form_factors(a, S, Model, P), Fv = [{C, element(1, fermion(S, Z, H, M, P))} || {C, M} <- Heavy],
                   Mix = case P of re -> {-1, tuple_to_list(pq_ew:self_energy(az, S, Model))}; im -> {0, [mixing_cut(S, Model)]} end,
                   {sum([scale((S - Z) / S * Cw / Sw, A1), scale(-1 / S, Mix) | [scale((S - Z) / S * C, F1) || {C, {F1, _}} <- Fv]]),
                    sum([scale((S - Z) / S * Cw / Sw, A2) | [scale((S - Z) / S * C, F2) || {C, {_, F2}} <- Fv]])}
           end,
    {R1, R2} = Part(re), {I1, I2} = Part(im), F = fun(X) -> lists:nth(3, from(-2, X)) end, {{F(R1), F(I1)}, {F(R2), F(I2)}}.

%% fermion pairs in the photon's mixing with the Z, below the threshold of W pairs
mixing_cut(S, #{fermions := Fs} = Model) ->
    lists:sum([begin {Gl, Gr} = pq_ew:couplings(Q, I3, Model), 2 / 3 * N * Q * (Gl + Gr) * (S + 2 * M) * pq_ee_int:cut(S, M, M) end || {N, Q, I3, M} <- Fs, Q /= 0]).

%% from g(al, nu), k1_al q_nu, q_al q_nu, k1_al k1_nu, q_al k1_nu times the vertex, with both bosons' indices transverse
project(L, S, Z, H) ->
    G = fun(K) -> sum([X || {K1, X} <- L, K1 =:= K]) end, X = (S + Z - H) / 2, R = X * X / (S * Z), O = 1 - R,
    X1 = sum([G(gg), scale(-1 / S, G(qq)), scale(-1 / Z, G(kk)), scale(X / S / Z, G(qk))]),
    X2 = sum([G(kq), scale(-X / Z, G(kk)), scale(-X / S, G(qq)), scale(R, G(qk))]),
    Det = inverse({0, [2 * O * O * S * Z, -2 * O * O * S * Z]}),
    {times(Det, plus(scale(S * Z * O * O, X1), scale(X * O, X2))), times(Det, plus(times({0, [2 + R, -2.0]}, X2), scale(X * O, X1)))}.

%% one of the electron's diagrams times the Born amplitude over the latter squared
over_born(G, S0, T0, Z0, H0) -> over_born(G, G, S0, T0, Z0, H0).
over_born(G, Which, S0, T0, Z0, H0) ->
    Qn = q(S0), Ps = [round(X * Qn) || X <- [S0, T0, Z0, H0]], [S, T, Z, H] = [X / Qn || X <- Ps], X = {S, T, Z + H - S - T, Z, H},
    [{born, N, D} | Own] = pq_ee_weak_zh_table:table(G), Rows = if Which =:= G -> Own; true -> pq_ee_weak_zh_table:table(Which) end,
    times(sum([times(coefficient(A, B, Ps, Qn), master(G, I, X)) || {I, A, B} <- Rows]), inverse(coefficient(N, D, Ps, Qn))).

master(va, {1, 0, 0, 0}, _) -> pq_ee_weak_gz:tadpole();
master(va, {0, 1, 1, 0}, {S, _, _, _, _}) -> pq_ee_weak_gz:massless(S);
master(va, {1, 1, 1, 0}, {S, _, _, _, _}) -> {0, [(?PI * ?PI / 6 - li2(1 + S)) / S]};
master(b3, {1, 1, 0, 0}, {_, _, _, Z, _}) -> pq_ee_weak_gz:massless(Z);
master(b3, {0, 0, 1, 1}, {_, _, _, _, H}) -> bubble(H, 1.0, 1.0);
master(b3, {1, 0, 0, 1}, {_, _, U, _, _}) -> pq_ee_weak_gz:bubble_t(U);
master(b3, {0, 1, 1, 0}, {_, T, _, _, _}) -> pq_ee_weak_gz:bubble_t(T);
master(b3, {1, 1, 0, 1}, {_, _, U, Z, _}) -> {0, [pq_zh_int:opposite(U, Z)]};
master(b3, {1, 1, 1, 0}, {_, T, _, Z, _}) -> {0, [pq_zh_int:opposite(T, Z)]};
master(b3, {1, 0, 1, 1}, {_, _, U, _, H}) -> {0, [pq_zh_int:corner(U, H)]};
master(b3, {0, 1, 1, 1}, {_, T, _, _, H}) -> {0, [pq_zh_int:corner(T, H)]};
master(b3, {1, 1, 1, 1}, {_, T, U, Z, H}) -> {0, [pq_zh_int:box_z(T, U, Z, H)]};
master(_, {0, 1, 0, 0}, _) -> pq_ee_weak_gz:tadpole();
master(_, {1, 0, 1, 0}, {_, T, _, _, _}) -> pq_ee_weak_gz:bubble_t(T);
master(_, {0, 1, 1, 0}, {_, _, _, Z, _}) -> bubble(Z, 1.0, 1.0);
master(_, {0, 0, 1, 1}, {_, _, _, _, H}) -> bubble(H, 1.0, 1.0);
master(_, {0, 1, 0, 1}, {S, _, _, _, _}) -> bubble(S, 1.0, 1.0);
master(_, {1, 1, 1, 0}, {_, T, _, Z, _}) -> {0, [pq_zh_int:corner(T, Z)]};
master(_, {1, 0, 1, 1}, {_, T, _, _, H}) -> {0, [pq_zh_int:corner(T, H)]};
master(_, {1, 1, 0, 1}, {S, _, _, _, _}) -> {0, [2 * pq_ew:c0(S) / S]};
master(_, {0, 1, 1, 1}, {S, _, _, Z, H}) -> {0, [pq_zh_int:triangle({S, Z, H, 1.0, 1.0, 1.0})]};
master(_, {1, 1, 1, 1}, {S, T, _, Z, H}) -> {0, [pq_zh_int:box_w(S, T, Z, H)]}.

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
