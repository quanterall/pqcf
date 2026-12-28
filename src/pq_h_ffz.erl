%% The decay H -> f fbar Z of a Higgs boson into a light lepton pair and a Z boson with the complete one-loop electroweak correction, hard photons with a
%% cut, and H -> two lepton pairs at lowest order: https://arxiv.org/abs/hep-ph/0506120.
%%
%% double/3, d^2 Gamma / (d s d cos), s the pair's mass^2 and theta the angle between f in the pair's rest frame and the Z:
%%   beta {Born(m) + Born(0) [ |1 + T|^2 - 1 + alpha / pi (g - 3/4) ]},   g = (c0 + 12 s z) / (sin^2 c0 + 8 s z),   c0 = lambda(1, s, z), units of MH^2.
%% T is the amplitude of e- e+ -> Z H (pq_ee_weak_zh) at the crossed invariants. The photon's part of T is as 1 / s, from H -> Z gamma, and its square
%% is more than the lowest order below a pair mass of 4 GeV. The Z's part at small s is longitudinal, so that the square matters more than the interference.
%%   Photons, virtual and real, all energies: the transverse and the longitudinal structure function of a massless pair, alpha/(4 pi) and alpha/(2 pi)
%% beyond the lowest order, turned into the angle; over all angles 3 alpha / (4 pi).
%%   The loops are for massless leptons, but the muon's velocity beta is kept, as in the paper.
%%
%% scheme gmu: the lowest order from the Fermi constant, alpha(0) in T, and T - Delta r in the square. scheme alpha0: alpha(0) everywhere.
%%
%% hard/2: Gamma(H -> f fbar gamma Z) with a least mass of fbar and the photon, all masses; traces by pq_dirac. The photon and the fermion pair
%% are one current: a transverse part for the vector and the axial coupling, and a longitudinal one for the axial coupling, as m^2.
%% four/2: two pairs of leptons through two virtual Z bosons, and the products of on-shell widths.
-module(pq_h_ffz).
-export([input/1, born/3, printed_born/3, double/3, single/2, width/1, hard/2, four/2, z_width/1]).

-define(PI, 3.141592653589793).

%% parameters: those of pq_ew with gz and gmu; lepton: electron, muon or tau; scheme: gmu or alpha0
-spec input(map()) -> map().
input(O) ->
    P = maps:merge((pq_ew:parameters())#{gz => 2.4952, gmu => 1.16637e-5}, maps:get(parameters, O, #{})), #{sw := Sw, cw := Cw} = M = pq_ew:model(P), #{alpha := Al, mw := Mw, mz := Mz} = P,
    Sc = maps:get(scheme, O, gmu), Gf = case Sc of gmu -> maps:get(gmu, P); alpha0 -> ?PI * Al / (math:sqrt(2) * Sw * Sw * Mw * Mw) end,
    Dr = case Sc of gmu -> element(2, pq_ew:delta_r(M)); alpha0 -> 0.0 end,
    P#{scheme => Sc, gf => Gf, dr => Dr, model => M, v => -0.5 + 2 * Sw * Sw, a => -0.5, zz => Mw * Mw / (Cw * Cw * Mz * Mz),
       ml => maps:get(case maps:get(lepton, O, electron) of electron -> me; muon -> mmu; tau -> mtau end, P)}.

lambda(A, B, C) -> (A - B - C) * (A - B - C) - 4 * B * C.
beta(S, #{ml := M}) -> math:sqrt(max(0.0, 1 - 4 * M * M / S)).
propagator(S, #{mz := Mz, gz := G}) -> Z = Mz * Mz, 1 / ((S - Z) * (S - Z) + Z * G * G).
k_born(S, #{gf := G, mz := Mz, mh := Mh} = P) -> G * G / (32 * math:pow(?PI, 3)) * math:sqrt(lambda(Mh * Mh, Mz * Mz, S)) * math:pow(Mz, 4) * Mh / 4 * propagator(S, P).

%% d^2 Gamma / (d s d cos) of the lowest order with the lepton's mass, 1/GeV, from the pair's current in the Z's propagator with q q / MZ^2
-spec born(float(), float(), map()) -> float().
born(S, C, #{v := V, a := A, ml := M, mz := Mz, mh := Mh} = P) ->
    Z = Mz * Mz, La = lambda(Mh * Mh, Z, S), Q = La / (4 * Z), B = beta(S, P), N = V * V + A * A,
    % sums over the Z's polarisations e of X^2, (q X)^2 and (D X)^2, X = e - q (e q)/MZ^2, D = p - pbar
    Xx = -3 - Q * (2 / Z - S / Z / Z), Qx = Q * (1 - S / Z) * (1 - S / Z), Dx = S * B * B + C * C * B * B * La / (4 * Z),
    B * k_born(S, P) * 8 * Z / math:pow(Mh, 4) * (N * (Qx - Dx) / 2 - Xx * (V * V * S / 2 + A * A * (S / 2 - 2 * M * M))).

%% the formula printed in the paper; it has no factor beta
-spec printed_born(float(), float(), map()) -> float().
printed_born(S, C, #{v := V, a := A, ml := M, mz := Mz, mh := Mh} = P) ->
    H = Mh * Mh, Z = Mz * Mz, F = M * M, N = V * V + A * A, Sn = 1 - C * C,
    k_born(S, P) * ((N * (Sn * (1 - 4 * F / S) + 4 * F / S) - 8 * A * A * F / Z) * (math:pow(1 - S / H, 2) - 2 * S * Z / H / H - 1 + math:pow(1 - Z / H, 2))
                    + 8 * N * S * Z / H / H * (1 + 2 * F / S)
                    + 4 * A * A * F / Z * (S * Z / H / H * math:pow(1 - S / Z, 2) + S / H * (-2 * S / Z - 2 + H / Z) - 12 * Z * Z / H / H)).

%% at a pair mass Rs (GeV) and cos theta: born and one_loop in 1/GeV; weak, photon_square (its part from the photon's exchange alone) and qed over the massless Born
-spec double(float(), float(), map()) -> #{born | one_loop | delta | weak | photon_square | qed := float()}.
double(Rs, C, P) -> double(Rs, C, P, loops(Rs, P)).

%% what does not depend on the angle
loops(Rs, #{model := Mo, mw := Mw}) -> S = Rs * Rs / Mw / Mw, {pq_ee_weak_zh:s_channel(S, Mo), pq_ee_weak_zh:photon(S, Mo)}.

double(Rs, C, #{model := #{z := Z, h := H} = Mo, mw := Mw, mz := Mz, mh := Mh, alpha := Al, dr := Dr} = P, {Sch, {{P1, I1}, {P2, I2}}}) ->
    S0 = Rs * Rs, S = S0 / Mw / Mw, La = lambda(Mh * Mh, Mz * Mz, S0), T = (Mz * Mz + (Mh * Mh - Mz * Mz - S0 - math:sqrt(La) * C) / 2) / Mw / Mw,
    K = Al / (4 * ?PI), {Gl, Gr, _} = pq_ee_born:couplings(#{mw => Mw, mz => Mz}), {B0, X, Y} = pq_ee_weak_zh:angular(S, T, Z, H), Xb = X / B0, Yb = Y / B0,
    {L, R} = pq_ee_weak_zh:amplitudes(S, T, Mo, Sch),
    % all but the photon's exchange, then the square of the sum; the boxes' square alone, 6e-4, is as if they were proportional to the Born amplitude
    Sq = fun(G, {T1, T2, Bb, Bk}) ->
                 {A1, A2, O1, O2} = {P1 / G, P2 / G, T1 - P1 / G - Dr, T2 - P2 / G}, With1 = O1 + Bb + O2 * Xb, With2 = O1 * Xb + Bk + O2 * Yb,
                 2 * (T1 - Dr + Bb + T2 * Xb) * K + K * K * (O1 * With1 + O2 * With2 + Bb * (O1 + Bb) + O2 * Bk + 2 * (A1 * With1 + A2 * With2))
         end,
    N = Gl * Gl + Gr * Gr, Ph = 2 / N * K * K * (P1 * P1 + I1 * I1 + 2 * (P1 * P2 + I1 * I2) * Xb + (P2 * P2 + I2 * I2) * Yb),
    Wk = (Gl * Gl * Sq(Gl, L) + Gr * Gr * Sq(Gr, R)) / N + Ph,
    X0 = S0 / Mh / Mh, X1 = Mz * Mz / Mh / Mh, C0 = lambda(1, X0, X1), Qed = Al / ?PI * ((C0 + 12 * X0 * X1) / ((1 - C * C) * C0 + 8 * X0 * X1) - 0.75),
    Bm = born(S0, C, P), One = Bm + beta(S0, P) * born(S0, C, P#{ml => 0.0}) * (Wk + Qed),
    #{born => Bm, one_loop => One, delta => One / Bm - 1, weak => Wk, photon_square => Ph, qed => Qed}.

%% over all angles, d Gamma / d s; everything is even in cos theta
-spec single(float(), map()) -> #{born | one_loop | delta := float()}.
single(Rs, P) ->
    Lo = loops(Rs, P), L = [{2 * W, double(Rs, C, P, Lo)} || {C, W} <- gauss(12), C > 0], [B, O] = [lists:sum([W * maps:get(K, D) || {W, D} <- L]) || K <- [born, one_loop]],
    #{born => B, one_loop => O, delta => O / B - 1}.

%% GeV; s = 4 m^2 (smax / 4 m^2)^x up to 30 GeV^2, where the square of the photon's exchange is as 1 / s, even in the angle of s beyond
-spec width(map()) -> #{born | one_loop | delta := float()}.
width(#{ml := M, mz := Mz, mh := Mh} = P) ->
    S0 = 4 * M * M, Max = (Mh - Mz) * (Mh - Mz), Mid = min(30.0, Max / 4),
    Ns = [{S0 + (Mid - S0) * (math:exp(5 * X) - 1) / (math:exp(5) - 1), W / 2 * (Mid - S0) * 5 * math:exp(5 * X) / (math:exp(5) - 1)} || {Y, W} <- gauss(16), X <- [(1 + Y) / 2]]
        ++ [{Max - (Max - Mid) * X * X, W * X * (Max - Mid)} || {Y, W} <- gauss(16), X <- [(1 + Y) / 2]],
    L = pmap(fun({S, W}) -> {W, single(math:sqrt(S), P)} end, Ns), [B, O] = [lists:sum([W * maps:get(K, D) || {W, D} <- L]) || K <- [born, one_loop]],
    #{born => B, one_loop => O, delta => O / B - 1}.

pmap(F, L) -> Me = self(), Ps = [spawn_link(fun() -> Me ! {self(), F(X)} end) || X <- L], [receive {Pid, R} -> R end || Pid <- Ps].
gauss(N) -> pq_top_gluon:legendre(N).

%% ---- hard photons ----

%% Gamma(H -> f fbar gamma Z) in GeV, the mass of fbar and the photon above Min (GeV), or {omega, W}: above (m^2 + 2 m W)^(1/2)
-spec hard(number() | {omega, float()}, map()) -> float().
hard(Cut, #{ml := M, mz := Mz, mh := Mh, alpha := Al, v := V, a := A} = P) ->
    F = M * M, Lo = case Cut of {omega, W} -> F + 2 * M * W; _ -> Cut * Cut end, Rm = math:sqrt(Lo), Smin = (Rm + M) * (Rm + M), Max = (Mh - Mz) * (Mh - Mz), Z = Mz * Mz,
    Lo > F orelse error({pq_h_ffz, {cut_below_the_lepton_mass, Rm}}), Tr = [{K, numbers(L, M, M4)} || {K, L, M4} <- lists:append([[{{I, J, W, v}, L, M}, {{I, J, W, a}, L, -M}] || {{I, J, W}, L} <- maps:to_list(traces())])],
    if Smin >= Max -> 0.0;
       true ->
           lists:sum(pmap(fun({X, Wx}) ->
                                  U = (1 + X) / 2, S = Max - (Max - Smin) * U * U, La = lambda(Mh * Mh, Z, S), Q = La / (4 * Z), Hi = math:pow(math:sqrt(S) - M, 2), Lg = math:log((Hi - F) / (Lo - F)),
                                  {T, L} = lists:foldl(fun({Y, Wy}, {T0, L0}) ->
                                                               % the photon's peak is as 1 / (tau - m^2)
                                                               D = (Lo - F) * math:exp(Lg * (1 + Y) / 2), {T1, L1} = pair_photon(S, F + D, F, V, A, Tr), J = Wy / 2 * Lg * D, {T0 + J * T1, L0 + J * L1}
                                                       end, {0.0, 0.0}, gauss(40)),
                                  % over the angles: transverse (- g + q q / s) / 3 times 3 + Q / s, longitudinal q q / s times Q (1 - s / MZ^2)^2 / s
                                  Wx * U * (Max - Smin) * k_born(S, P) * 8 * Z / math:pow(Mh, 4) * Al / ?PI * (T / 3 * (3 + Q / S) + L * Q / S * math:pow(1 - S / Z, 2))
                          end, gauss(48)))
    end.

%% the traces of the pair's current with a photon, summed over the photon's polarisations, contracted with - g and with q q: polynomials in the scalar products.
%% k1: the photon from f, k2: from fbar. An axial current is a vector current with the opposite sign of the mass on fbar's side, m4 = - m
traces() ->
    P3 = p3, P4 = p4, K = k, Gm = fun(X) -> {idx, X} end, Vc = fun(X) -> {vec, X} end,
    One = [{1, [], [Gm(e), Vc(P3), Gm(m)]}, {1, [], [Gm(e), Vc(K), Gm(m)]}, {1, [m3], [Gm(e), Gm(m)]}],
    Two = [{-1, [], [Gm(m), Vc(P4), Gm(e)]}, {-1, [], [Gm(m), Vc(K), Gm(e)]}, {1, [m4], [Gm(m), Gm(e)]}],
    Conj = fun(L) -> [{C, Ms, lists:reverse(G)} || {C, Ms, G} <- L] end, S3 = [{1, [], [Vc(P3)]}, {1, [m3], []}], S4 = [{1, [], [Vc(P4)]}, {-1, [m4], []}],
    Put = fun(g, G) -> [{-1, G}]; (qq, G) -> lists:foldl(fun(_, Acc) -> lists:append([[{C, replace(X, H)} || X <- [P3, P4, K]] || {C, H} <- Acc]) end, [{1, G}], [1, 2]) end,
    maps:from_list([{{I, J, W}, lists:append([[{-C1 * C2 * C3 * C4 * C5 * Cf, M1 ++ M2 ++ M3 ++ M4, Kd, Dots} || {C5, G} <- Put(W, G1 ++ G2 ++ G3 ++ G4), {{Kd, Dots, []}, Cf} <- maps:to_list(pq_dirac:trace(G))]
                                                 || {C1, M1, G1} <- S3, {C2, M2, G2} <- X1, {C3, M3, G3} <- S4, {C4, M4, G4} <- Conj(X2), (length(G1) + length(G2) + length(G3) + length(G4)) rem 2 =:= 0])}
                    || {I, X1} <- [{1, One}, {2, Two}], {J, X2} <- [{1, One}, {2, Two}], W <- [g, qq]]).
%% the first index m becomes the vector X
replace(X, L) -> {A, [_ | B]} = lists:splitwith(fun(G) -> G =/= {idx, m} end, L), A ++ [{vec, X} | B].

%% at the masses^2 S of all three and Tau of fbar and the photon, over the angle of the photon: {transverse, longitudinal} with couplings, times the phase space over that of the pair
pair_photon(S, Tau, F, V, A, Tr) ->
    K4 = (Tau - F) / 2,                             % k.p4
    La = math:sqrt(max(0.0, lambda(S, Tau, F))), R = (Tau - F) / Tau,
    % p3.k between its limits, in the logarithm of the propagator
    P3x = S - F - Tau, Mid = P3x * R / 4, Half = La * R / 4, B0 = Mid + Half, A0 = R * R * F * Tau / (4 * B0), Lg = math:log(B0 / A0),
    {T, L} = lists:foldl(fun({Y, W}, {T0, L0}) ->
                                 K3 = A0 * math:exp(Lg * (1 + Y) / 2), P34 = S / 2 - F - K3 - K4, J = W / 2 * Lg * K3 / (2 * Half), Den = {2 * K3, 2 * K4},
                                 [Gv, Ga, Qv, Qa] = [lists:sum([value(L1, P34, K3, K4) / (element(I, Den) * element(H, Den)) || {{I, H, X1, C1}, L1} <- Tr, X1 =:= X, C1 =:= C]) || {X, C} <- [{g, v}, {g, a}, {qq, v}, {qq, a}]],
                                 {T0 + J * (V * V * (Gv + Qv / S) + A * A * (Ga + Qa / S)), L0 + J * (V * V * Qv + A * A * Qa) / S}
                         end, {0.0, 0.0}, gauss(12)),
    % e^2 = 4 pi alpha; three bodies: d tau / (2 pi) x 2 bodies x 2 bodies, over 2 bodies without the velocity and the 2 of d cos
    Ps = La / S * R / (8 * ?PI) / (2 * ?PI) * 4 * ?PI * ?PI / 4 * 2, {T * Ps, L * Ps}.
%% a trace at the masses M3 of f and M4 of fbar's side as a polynomial [{coefficient, {powers of p3.p4, k.p3, k.p4}}]
numbers(L, M3, M4) ->
    maps:to_list(lists:foldl(fun({C, Ms, Kd, Dots}, Acc) ->
                                     N = fun(X) -> length([D || D <- Dots, D =:= X]) end, F = N({p3, p3}) + N({p4, p4}),
                                     Cf = C * math:pow(4, Kd) * math:pow(M3 * M3, F) * lists:foldl(fun(m3, Y) -> Y * M3; (m4, Y) -> Y * M4 end, 1.0, Ms),
                                     case N({k, k}) of 0 -> maps:update_with({N({p3, p4}), N({k, p3}), N({k, p4})}, fun(Y) -> Y + Cf end, Cf, Acc); _ -> Acc end
                             end, #{}, L)).
value(L, X, Y, Z) -> lists:foldl(fun({{A, B, C}, Cf}, Acc) -> Acc + Cf * power(X, A) * power(Y, B) * power(Z, C) end, 0.0, L).
power(_, 0) -> 1.0;
power(X, N) -> X * power(X, N - 1).

%% ---- two pairs of leptons ----

%% Gamma(Z -> l- l+), massless leptons, lowest order
-spec z_width(map()) -> float().
z_width(#{gf := G, mz := Mz, v := V, a := A}) -> G * math:pow(Mz, 3) / (6 * math:sqrt(2) * ?PI) * (V * V + A * A).

%% H -> mu- mu+ mu- mu+ in GeV without the effects of identical leptons but for the factor 1/2. complete: two virtual Z bosons; single:
%% Gamma(H -> 2 mu Z) Gamma(Z -> 2 mu) / Gamma_Z; double: Gamma(H -> Z Z) (Gamma(Z -> 2 mu) / Gamma_Z)^2. MH in GeV
-spec four(complete | single | double, map()) -> float().
four(complete, #{mh := Mh, mz := Mz, gz := Gz} = P) ->
    W = z_width(P), Mg = Mz * Gz, H = Mh * Mh, Z = Mz * Mz,
    % d s / ((s - z)^2 + z G^2) evenly in the angle of the Breit-Wigner factor
    Nodes = fun(Top) ->
                    {A, B} = {math:atan(-Z / Mg), math:atan((Top - Z) / Mg)}, Cs = lists:usort([A] ++ [X || X <- [-1.45, 0.0, 1.45], X > A, X < B] ++ [B]),
                    [{Z + Mg * math:tan(Lo + (Hi - Lo) * (1 + X) / 2), Wt / 2 * (Hi - Lo)} || {Lo, Hi} <- lists:zip(lists:droplast(Cs), tl(Cs)), {X, Wt} <- gauss(16)] end,
    0.5 * lists:sum([W1 * W2 * S1 * S2 / Z / Z * W * W / (?PI * ?PI * Gz * Gz) * on_shell(H, S1, S2, P) || {S1, W1} <- Nodes(H), S1 > 0, {S2, W2} <- Nodes(math:pow(Mh - math:sqrt(S1), 2)), S2 > 0]);
four(single, #{mz := Mz, mh := Mh, gz := G} = P) ->
    Max = (Mh - Mz) * (Mh - Mz), Z = Mz * Mz, Mg = Mz * G, {A, B} = {math:atan(-Z / Mg), math:atan((Max - Z) / Mg)}, Cs = lists:usort([A] ++ [X || X <- [-1.45, 0.0, 1.45], X > A, X < B] ++ [B]),
    z_width(P) / G * z_width(P) / (?PI * G) * lists:sum([Wt / 2 * (Hi - Lo) * S / Z * on_shell(Mh * Mh, S, Z, P)
                                                         || {Lo, Hi} <- lists:zip(lists:droplast(Cs), tl(Cs)), {X, Wt} <- gauss(24), S <- [Z + Mg * math:tan(Lo + (Hi - Lo) * (1 + X) / 2)], S > 0]);
four(double, #{mz := Mz, mh := Mh, gz := G} = P) when Mh > 2 * Mz -> math:pow(z_width(P) / G, 2) / 2 * on_shell(Mh * Mh, Mz * Mz, Mz * Mz, P);
four(double, _) -> 0.0.

%% the width of H -> Z Z for two different bosons of masses^2 S1 and S2
on_shell(H, S1, S2, #{gf := G, mz := Mz}) ->
    La = lambda(H, S1, S2), if La =< 0 -> 0.0; true -> G * math:pow(Mz, 4) / (2 * math:sqrt(2) * ?PI * math:pow(H, 1.5)) * math:sqrt(La) * (2 + (H - S1 - S2) * (H - S1 - S2) / (4 * S1 * S2)) end.
