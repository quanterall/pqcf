%% A light lepton pair, a Higgs boson and a photon, one loop:
%%   annihilation  e- e+ -> gamma H;   production  e- gamma -> e- H;   decay  H -> mu- mu+ gamma (loops, lowest order and their interference).
%% All three are one amplitude, not suppressed by the lepton's mass, at different signs of S (lepton pair), T and U (a lepton and the photon), S + T + U = MH^2:
%%   e^4 / (16 pi^2 MW) sum over the helicities h of  u(q1) [ (k q2 g(nu) - q2(nu) k/) b1 + (k q1 g(nu) - q1(nu) k/) b2 ] P_h v(q2).
%% Diagrams: gamma* and Z* -> gamma H through W bosons and fermions, W and Z boxes, the counterterm of the Z-photon mixing; comparison/sanc/h_gamma_diagrams.erl
%% writes the coefficients of the integrals (pq_h_gamma_table). The poles cancel and the amplitude is transverse (check/3, a test).
%% printed/3 is the same amplitude from the form factors printed in arXiv:hep-ph/0702115, an independent evaluation.
%% The integrals are complex: a value is {real, imaginary}. Units of the amplitude: MW = 1.
-module(pq_h_gamma).
-export([input/1, amplitude/3, check/3, printed/3, annihilation/1, production/1, decay/1, decay_mass/2, resonance/1, z_gamma_width/1, scheme/1]).

-import(pq_eps, [coefficient/4, from/2, plus/2, times/2, inverse/1]).
-import(pq_loop64, [cadd/2, csub/2, cmul/2, cdiv/2, cscale/2, csum/1]).

-define(PI, 3.141592653589793).
-define(GEV2_FB, 3.8937937e11).
-define(Q, 16777216).                                                   % invariants are rounded to 1/Q
-define(O, {0.0, 0.0}).

%% options: parameters of pq_ew and alpha, me, mmu, gmu; rs (GeV) of the two scattering processes; from, to (GeV): limits of the pair's mass in the decay;
%% nodes (16); flip: with the part of e gamma -> e H in which the electron's helicity changes (true)
-spec input(map()) -> map().
input(O) ->
    P = maps:merge(#{alpha => 1 / 137.03599911, gmu => 1.16637e-5, mw => 80.403, mz => 91.1876, gz => 2.4952, mh => 150.0, me => 0.51099892e-3, mmu => 0.105658369,
                     mtau => 1.77699, mu => 0.062, md => 0.083, mc => 1.5, ms => 0.215, mt => 174.2, mb => 4.7, nodes => 16, flip => true}, O),
    M = pq_ew:model(P), P#{model => M, ct => pq_ew:counterterms(M)}.

%% widths in the G_mu scheme over those with alpha(0)
-spec scheme(map()) -> float().
scheme(O) -> #{gmu := G, alpha := Al, mw := Mw, model := #{sw := Sw}} = input(O), math:sqrt(2) * G * Sw * Sw * Mw * Mw / ?PI / Al.

%% e- e+ -> gamma H, fb
-spec annihilation(map()) -> float().
annihilation(O) ->
    #{rs := E, mh := Mh, mw := Mw, alpha := Al, nodes := N} = P = input(O), {S, H} = {E * E / Mw / Mw, Mh * Mh / Mw / Mw}, D = S - H,
    D > 0 orelse error({pq_h_gamma, {below_threshold, E}}),
    %% the W boxes vary over T, U of order MW^2: ln(1 + |T|) from one direction to the middle, ln(1 + |U|) from the other
    L = math:log(1 + D / 2), R = pq_top_weak:spread(
          fun({X, W}) -> Y = math:exp(L * (X + 1) / 2), A = 1 - Y, W * L / 2 * Y * S / 2 * lists:sum([squares(T, -D - T, loops(S, T, 0.0, P)) || T <- [A, -D - A]]) end, pq_top_gluon:legendre(N)),
    ?GEV2_FB / Mw / Mw * lists:sum(R) * math:pow(Al, 4) / 4 / (16 * ?PI * S * S).

%% e- gamma -> e- H, fb. The photon exchange gives 1 / Q^2, cut by the electron's mass; below Q^2 = MW^2 / 1000 the pole alone is integrated exactly
-spec production(map()) -> float().
production(O) ->
    #{rs := E, mh := Mh, mw := Mw, alpha := Al, me := Me, nodes := N, flip := Fl} = P = input(O), W2 = Mw * Mw, {S, H, M2, Q0} = {E * E / W2, Mh * Mh / W2, Me * Me / W2, 1.0e-3},
    D = S - H, D > 0 orelse error({pq_h_gamma, {below_threshold, E}}),
    F = fun(Q) -> Q * Q * squares(S, D - Q, loops(-Q, S, 0.0, P)) / 2 end,
    Lo = M2 * H * H / S / D, Flip = case Fl of true -> 2 * M2 * H * H / (S * S + D * D) * (1 / Lo - 1 / Q0); false -> 0.0 end, L = math:log(D / Q0),
    R = pq_top_weak:spread(fun({X, W}) -> W / 2 * L * F(Q0 * math:exp(L * (X + 1) / 2)) end, pq_top_gluon:legendre(N + N div 2)),
    ?GEV2_FB / W2 * (F(Q0) * (math:log(Q0 / Lo) - Flip) + lists:sum(R)) * math:pow(Al, 4) / 4 / (16 * ?PI * S * S).

%% H -> mu- mu+ gamma with the pair's mass between from and to, GeV
-spec decay(map()) -> #{born | interference | loops => float()}.
decay(O) ->
    #{mz := Mz, gz := Gz, mh := Mh, mmu := Mm} = P = input(O), {Lo, Hi} = {max(maps:get(from, P, 0.0), 2 * Mm * (1 + 1.0e-9)), min(maps:get(to, P, Mh), Mh * (1 - 1.0e-9))},
    Log = fun(A, B) -> {A, B, fun math:log/1, fun math:exp/1, fun(Q) -> Q end} end,
    Peak = fun(A, B) -> {A, B, fun(Q) -> math:atan((Q * Q - Mz * Mz) / Mz / Gz) end, fun(Y) -> math:sqrt(Mz * Mz + Mz * Gz * math:tan(Y)) end,
                         fun(Q) -> X = (Q * Q - Mz * Mz) / Mz / Gz, Mz * Gz * (1 + X * X) / 2 / Q end} end,
    Mid = fun(K, A, B) -> {X, Y} = {max(A, Lo), min(B, Hi)}, [K(X, Y) || Y > X] end,
    Pts = lists:append([[{Back(Y), W * (V - U) / 2 * J(Back(Y))} || {X, W} <- pq_top_gluon:legendre(12), Y <- [(U + V + (V - U) * X) / 2]]
                        || {A, B, To, Back, J} <- Mid(Log, 0.0, 2.0) ++ Mid(Log, 2.0, Mz - 15) ++ Mid(Peak, Mz - 15, Mz - 3) ++ Mid(Peak, Mz - 3, Mz + 3) ++ Mid(Peak, Mz + 3, Mz + 15)
                               ++ Mid(Log, Mz + 15, (Mz + 15 + Mh) / 2) ++ Mid(Log, (Mz + 15 + Mh) / 2, Mh), {U, V} <- [{To(A), To(B)}]]),
    R = pq_top_weak:spread(fun({Q, W}) -> maps:map(fun(_, V) -> W * V end, mass(Q, P)) end, Pts),
    {Bl, Bh} = {math:log(Lo), math:log(Hi)}, Born = lists:sum([W * (V - U) / 2 * Q * born_mass(Q, P) || {U, V} <- pieces(Bl, Bh, Mh), {X, W} <- pq_top_gluon:legendre(24), Q <- [math:exp((U + V + (V - U) * X) / 2)]]),
    #{born => Born, interference => lists:sum([maps:get(interference, X) || X <- R]), loops => lists:sum([maps:get(loops, X) || X <- R])}.

%% the lowest order rises at both ends of the spectrum: smaller pieces there
pieces(L, H, Mh) ->
    Top = [math:log(Mh * (1 - math:pow(2, -K))) || K <- lists:seq(1, 24)], Low = [L + math:pow(2, -K) || K <- lists:seq(0, 12)],
    C = lists:usort([L, H] ++ [X || X <- Top ++ Low, X > L, X < H]), lists:zip(lists:droplast(C), tl(C)).

%% d width / d mass of the pair at the mass Q (GeV), no unit
-spec decay_mass(number(), map()) -> #{born | interference | loops => float()}.
decay_mass(Q, O) -> P = input(O), (mass(float(Q), P))#{born => born_mass(float(Q), P)}.

born_mass(Q, #{mh := Mh, mmu := M, mw := Mw, alpha := Al, model := #{sw := Sw}}) ->
    W0 = Al * M * M * Mh / (8 * Sw * Sw * Mw * Mw) * math:pow(1 - 4 * M * M / Mh / Mh, 1.5), X = 1 - Q * Q / Mh / Mh, B = math:sqrt(max(0.0, 1 - 4 * M * M / Q / Q)),
    W0 * Al / ?PI * 2 * Q / Mh / Mh * ((1 + (1 - X) * (1 - X)) / X * 2 * math:atanh(B) - 2 * (1 - X) / X * B).

mass(Q, #{mh := Mh, mw := Mw, mmu := Mm, gz := Gz, alpha := Al, nodes := N, model := #{sw := Sw}} = P) ->
    {S, H, M2} = {Q * Q / Mw / Mw, Mh * Mh / Mw / Mw, Mm * Mm / Mw / Mw}, D = H - S, B = math:sqrt(max(0.0, 1 - 4 * M2 / S)), Y = math:atanh(B),
    Ed = maps:get(edge, P, 1.0e-3) * D,
    %% the amplitude is smooth where T or U vanishes, but its coefficients have T U in the denominator: it is taken at the distance Ed there
    At = fun(C) -> T = D / 2 * (1 - B * C), {T, D - T, loops(S, min(max(T, Ed), D - Ed), Gz / Mw, P)} end, G = pq_top_gluon:legendre(N),
    L = lists:sum([W * spins(S, M2, U / 2, T / 2, A) || {C, W} <- G, {T, U, A} <- [At(C)]]),
    %% poles of the lowest order at 1 - B C = 0 and 1 + B C = 0
    I = lists:sum([W * Y * (1 - Th * Th) / B * crossed(S, M2, U / 2, T / 2, A) || {X, W} <- G, Th <- [math:tanh(Y * X)], {T, U, A} <- [At(Th / B)]]),
    F = Mw / (2 * math:sqrt(H)) * 2 * Q / Mw / Mw / (2 * ?PI) * D / (8 * ?PI * H) * B / (8 * ?PI) / 2, E2 = 4 * ?PI * Al, C2 = E2 * E2 / (16 * ?PI * ?PI),
    #{loops => F * C2 * C2 * L, interference => F * 2 * C2 * E2 / (2 * Sw) * I}.

%% the sum over the spins of leptons of mass^2 M2: the loops squared, and their product with the lowest order m [...]; K1, K2 the photon times q1, q2; T = 2 K2
spins(S, M2, K1, K2, {{L1, L2}, {R1, R2}}) ->
    [V1, V2, A1, A2] = [cscale(0.5, X) || X <- [cadd(L1, R1), cadd(L2, R2), csub(R1, L1), csub(R2, L2)]],
    4 * S * (K2 * K2 * norm(V1) + K1 * K1 * norm(V2)) + 8 * M2 * (K1 + K2) * (K1 + K2) * re(V1, V2)
        + (4 * S - 16 * M2) * (K2 * K2 * norm(A1) + K1 * K1 * norm(A2)) + 8 * M2 * (K1 - K2) * (K1 - K2) * re(A1, A2).
crossed(S, M2, K1, K2, {{{L1, _}, {L2, _}}, {{R1, _}, {R2, _}}}) ->
    {V1, V2} = {(L1 + R1) / 2, (L2 + R2) / 2}, -4 * M2 * ((S - 2 * M2 - M2 * (K1 / K2 + K2 / K1)) * (V1 + V2) + (K1 + K2) * (K1 + K2) * (V1 / K1 + V2 / K2)).

norm({X, Y}) -> X * X + Y * Y.
re({X, Y}, {U, V}) -> X * U + Y * V.
squares(T, U, {{L1, L2}, {R1, R2}}) -> T * T * (norm(L1) + norm(R1)) + U * U * (norm(L2) + norm(R2)).

%% H -> gamma Z, GeV
-spec z_gamma_width(map()) -> float().
z_gamma_width(O) -> #{mz := Mz} = P = input(O), off_shell(Mz * Mz, P).
%% the same for a Z of mass^2 S with the coupling at S = MZ^2
off_shell(S, #{mh := Mh, mz := Mz, mw := Mw, alpha := Al, model := #{sw := Sw, h := H, z := Z} = M}) ->
    {_, F} = finite(b_z(Z, H, Sw * Sw, M)), D = Mh * Mh - S,
    true = is_float(Mz), D * D / 2 * math:pow(4 * ?PI * Al, 3) / math:pow(16 * ?PI * ?PI, 2) * norm(F) / Mw / Mw * D / (16 * ?PI * Mh * Mh * Mh).

%% H -> gamma Z followed by Z -> mu- mu+, both of order one loop and lowest order, with the propagator of the Z between from and MH
-spec resonance(map()) -> float().
resonance(O) ->
    #{mh := Mh, mz := Mz, gz := Gz, alpha := Al, mmu := Mm, model := M} = P = input(O), {L, R} = pq_ew:couplings(-1, -0.5, M), Lo = max(maps:get(from, P, 0.0), 2 * Mm),
    [A, B] = [math:atan((X * X - Mz * Mz) / Mz / Gz) || X <- [Lo, Mh]], K = 64,
    lists:sum([W * (B - A) / 2 / K / ?PI * off_shell(S, P) * Al * S / Mz / 6 * (L * L + R * R) / Gz
               || J <- lists:seq(0, K - 1), {X, W} <- pq_top_gluon:legendre(4), S <- [Mz * Mz + Mz * Gz * math:tan(A + (B - A) * (J + (X + 1) / 2) / K)]]).

%% ---- the amplitude ----

%% {left, right}, each {b1, b2}, at S and T (GeV^2)
-spec amplitude(float(), float(), map()) -> {{complex(), complex()}, {complex(), complex()}}.
-type complex() :: {float(), float()}.
amplitude(S, T, O) -> #{mw := Mw} = P = input(O), loops(S / Mw / Mw, T / Mw / Mw, 0.0, P).

loops(S, T, Gz, P) -> {[_, {_, L1}, {_, L2}], [_, {_, R1}, {_, R2}]} = parts(S, T, Gz, P), {{L1, L2}, {R1, R2}}.

%% the largest pole and the largest violation of transversality, relative to the amplitude
-spec check(float(), float(), map()) -> {float(), float()}.
check(S0, T0, O) ->
    #{mw := Mw, model := #{h := H}} = P = input(O), {S, T} = {S0 / Mw / Mw, T0 / Mw / Mw}, U = H - S - T, {L, R} = parts(S, T, 0.0, P),
    Ab = fun(X) -> math:sqrt(norm(X)) end, One = fun([{Pa, A}, {P1, B1}, {P2, B2}]) -> N = abs(T) * Ab(B1) + abs(U) * Ab(B2),
        {(Ab(Pa) + abs(T) * Ab(P1) + abs(U) * Ab(P2)) / N, Ab(csum([A, cscale(-T / 2, B1), cscale(-U / 2, B2)])) / N} end,
    {A1, B1} = One(L), {A2, B2} = One(R), {max(A1, A2), max(B1, B2)}.

%% {a, b1, b2} = {pole, finite part} for the left and the right helicity; S, T over MW^2, Gz the Z's width over MW
parts(S, T, Gz, #{model := M, ct := Ct}) ->
    #{sw := Sw, cw := Cw, z := Z, h := H} = M, U = H - S - T, {Gm, Gp} = pq_ew:couplings(-1, -0.5, M), X2 = Sw * Sw,
    {A1, B1} = vertex(a, S, H, X2), {A2, B2} = vertex(z, S, H, X2), Fv = fermions(S, H, M),
    Fa = fun(J) -> sum([scaled(-Q * Q * C, element(J, V)) || {Q, _, C, V} <- Fv]) end, Fz = fun(J) -> sum([scaled(Q * G * C, element(J, V)) || {Q, G, C, V} <- Fv]) end,
    Mix = {{-1, tuple_to_list(maps:get(za, Ct))}, {0, [0.0]}},
    Ta = {sum([scaled(1 / Sw, A1), Fa(1)]), sum([scaled(1 / Sw, B1), Fa(2)])},
    Tz = {sum([scaled(1 / (X2 * Cw), A2), Fz(1), scaled(0.5 / (Sw * Cw * Cw), Mix)]), sum([scaled(1 / (X2 * Cw), B2), Fz(2)])},
    [W1, W2, W4] = [both(G, S, T, U, H, 1.0) || G <- [b1, b2, b4]],
    Wb = [sum([scaled(1 / (2 * X2 * Sw) * C, element(J, V)) || {C, V} <- [{1, W1}, {0.5, W2}, {1, W4}]]) || J <- [1, 2, 3]],
    Z3 = structures(b3, S / Z, T / Z, H / Z), Z4 = both(b4, S, T, U, H, Z),
    Zb = [scaled(F / (Sw * Cw * Cw) / Z, sum([element(J, Z3), element(J, Z4)])) || {J, F} <- [{1, 1}, {2, 1 / Z}, {3, 1 / Z}]],
    Pz = cdiv({1.0, 0.0}, {S - Z, Gz * math:sqrt(Z)}),
    Hel = fun(G, Left) ->
                  [begin
                       I = min(J, 2), {Q1, R1} = finite(scaled(1 / S, element(I, Ta))), {Q2, R2} = finite(scaled(G, element(I, Tz))),
                       {Q3, R3} = finite(sum([scaled(G * G, lists:nth(J, Zb)) | [lists:nth(J, Wb) || Left]])), {csum([Q1, cmul(Q2, Pz), Q3]), csum([R1, cmul(R2, Pz), R3])}
                   end || J <- [1, 2, 3]]
          end,
    {Hel(Gm, true), Hel(Gp, false)}.

%% {charge, vector coupling, factor, vertex} of the fermions in the triangle
fermions(S, H, #{sw := Sw, fermions := Fs} = M) ->
    [{Q, (L + R) / 2, N * Mf / Sw, vertex(fv, S, H, Mf)} || {N, Q, I, Mf} <- Fs, Mf > 1.0e-5, Q /= 0, {L, R} <- [pq_ew:couplings(Q, I, M)]].

%% the coupling of the Z, a photon and the Higgs boson
b_z(S, H, X2, #{sw := Sw, cw := Cw} = M) -> sum([scaled(1 / (Sw * Sw * Cw), element(2, vertex(z, S, H, X2))) | [scaled(Q * G * C, element(2, V)) || {Q, G, C, V} <- fermions(S, H, M)]]).

%% a box and the one with the leptons exchanged
both(G, S, T, U, H, Z) -> {A1, B1, C1} = structures(G, S / Z, T / Z, H / Z), {A2, B2, C2} = structures(G, S / Z, U / Z, H / Z), {sum([A1, A2]), sum([B1, C2]), sum([C1, B2])}.

%% {a, b1, b2} of a box, a g(nu) - b1 q2(nu) k/ - b2 q1(nu) k/, from its projections; the sum over the photon's index in 4 - 2 eps dimensions
structures(G, S0, T0, H0) ->
    Ps = [round(X * ?Q) || X <- [S0, T0, H0]], [S, T, H] = [X / ?Q || X <- Ps], U = H - S - T, X = {S, T, U, H}, Tb = pq_h_gamma_table:table(G),
    [Pg, P1, P2, Pk] = [row(proplists:get_value(K, Tb), Ps, fun(I) -> master(G, I, X) end) || K <- [g, p1, p2, k]], N = 2 * T * U, {K1, K2} = {-T / 2, -U / 2},
    D = fun(L, {A, B}) -> {times(L, A), times(L, B)} end,
    A = D(inverse({0, [-1.0, 2.0]}), sum([scaled(1 / N, Pk), scaled(-2 * K1 / S / N, P2), scaled(-2 * K2 / S / N, P1), scaled(1 / (2 * S), Pg)])),
    C = sum([scaled(1 / N, Pg), D({0, [4 * S / N, -4 * S / N]}, A)]),
    {A, sum([scaled(2 / S / N, P2), scaled(-2 * K2 / S, C)]), sum([scaled(2 / S / N, P1), scaled(-2 * K1 / S, C)])}.

%% {A, B} of a boson of mass^2 S -> photon H: A g(mu, nu) + B k(mu) q(nu); V = sin^2 for the W's vertices, the fermion's mass^2 for fv
vertex(G, S0, H0, V0) ->
    Ps = [round(X * ?Q) || X <- [S0, H0, V0]], [S, H, V] = [X / ?Q || X <- Ps], M = case G of fv -> V; _ -> 1.0 end, Tb = pq_h_gamma_table:table(G),
    [Pg, Pkq, Pkk, Pqk] = [row(proplists:get_value(K, Tb), Ps, fun(I) -> triangle(I, S, H, M) end) || K <- [gg, kq, kk, qk]],
    X = (S - H) / 2, C = scaled(1 / X / X, Pkk), P = sum([scaled(1 / X, Pqk), scaled(-S, C)]), R = sum([scaled(1 / X, Pkq), scaled(-S, C)]),
    {Y1, Y2} = sum([Pg, scaled(-S, C), scaled(-1, P), scaled(-1, R)]), I = inverse({0, [2.0, -2.0]}), A = {times(I, Y1), times(I, Y2)}, {A, scaled(1 / X, sum([P, scaled(-1, A)]))}.

%% ---- values {series in eps of the real part, of the imaginary part} ----

sum(L) -> lists:foldl(fun({A, B}, {C, D}) -> {plus(A, C), plus(B, D)} end, {{-2, []}, {-2, []}}, L).
scaled(K, {A, B}) -> {times({0, [K]}, A), times({0, [K]}, B)}.
row(Rows, Ps, F) -> sum([{times(C, M), times(C, Im)} || {I, N, D} <- Rows, C <- [coefficient(N, D, Ps, ?Q)], {M, Im} <- [F(I)]]).
finite({A, B}) -> [_, Pa, Fa | _] = from(-2, A), [_, Pb, Fb | _] = from(-2, B), {{Pa, Pb}, {Fa, Fb}}.

no_pole({R, I}) -> {{0, [R]}, {0, [I]}}.
bubble({R, I}) -> {{-1, [1.0, R]}, {0, [I]}}.
tadpole(M) -> L = math:log(M), {{-1, [M, M * (1 - L), M * (1 - L + L * L / 2)]}, {0, [0.0]}}.

triangle({1, 1, 0}, S, _, M) -> bubble(pq_loop64:b0(S, M));
triangle({1, 0, 1}, _, H, M) -> bubble(pq_loop64:b0(H, M));
triangle({0, 1, 1}, _, _, M) -> {{-1, [1.0, -math:log(M)]}, {0, [0.0]}};
triangle({1, 1, 1}, S, H, M) -> no_pole(pq_loop64:c0(S, H, M));
triangle(_, _, _, M) -> tadpole(M).

%% b3: two massless lines next to the photon and two Z bosons; b1, b2, b4: one massless line or none, W bosons (or Z bosons, scaled)
master(_, {A, B, C, D}, _) when A + B + C + D =:= 1 -> tadpole(1.0);
master(_, {0, 0, 1, 1}, {_, _, _, H}) -> bubble(pq_loop64:b0(H, 1.0));
master(b3, {1, 0, 0, 1}, {_, _, U, _}) -> mixed_eps(U);
master(b3, {0, 1, 1, 0}, {_, T, _, _}) -> mixed_eps(T);
master(b3, {1, 0, 1, 1}, {_, _, U, H}) -> no_pole(corner(U, H));
master(b3, {0, 1, 1, 1}, {_, T, _, H}) -> no_pole(corner(T, H));
master(b3, {1, 1, 1, 1}, {_, T, U, H}) -> {{P, Ip}, {R, I}} = z_box(T, U, H), {{-1, [P, R]}, {-1, [Ip, I]}};
master(_, {1, 0, 1, 0}, {_, T, _, _}) -> bubble(mixed(T));
master(_, {0, 1, 0, 1}, {S, _, _, _}) -> bubble(pq_loop64:b0(S, 1.0));
master(_, {0, 1, 1, 0}, _) -> {{-1, [1.0, 0.0]}, {0, [0.0]}};
master(_, {1, 1, 1, 0}, {_, T, _, _}) -> no_pole(cscale(-1 / T, li2(T)));
master(_, {1, 1, 0, 1}, {S, _, _, _}) -> no_pole(cscale(2, pq_loop64:c0(S, 1.0)));
master(_, {0, 1, 1, 1}, {S, _, _, H}) -> no_pole(pq_loop64:c0(S, H, 1.0));
master(_, {1, 0, 1, 1}, {_, T, _, H}) -> no_pole(corner(T, H));
master(_, {1, 1, 1, 1}, {S, T, _, H}) -> no_pole(w_box(S, T, H)).

%% ---- integrals, masses 1 and 0, invariants with + i 0 ----

ln(X) -> {math:log(max(1.0e-300, abs(X))), if X < 0 -> -?PI; true -> 0.0 end}.
li2(T) -> {pq_eps:li2(T), if T > 1 -> ?PI * math:log(T); true -> 0.0 end}.
%% bubble of masses 0 and 1, and its order eps
mixed(T) -> {L, I} = ln(1 - T), K = (1 - T) / T, {2 + K * L, K * I}.
mixed_eps(T) ->
    {A, B} = mixed(T), {C, D} = integral(fun(X) -> L = cadd({math:log(X), 0.0}, ln(1 - T * (1 - X))), cscale(0.5, cmul(L, L)) end, cuts([1 - 1 / T])), {{-1, [1.0, A, C]}, {0, [B, D]}}.
%% triangle of masses 0, 1, 1 with the legs 0, T, H
corner(T, H) ->
    cscale(-1, integral(fun(X) -> D1 = 1 - H * X * (1 - X), D0 = 1 - T * X, E = D1 - D0, case abs(E) < 1.0e-9 * (abs(D0) + 1.0e-300) of true -> {1 / D0, 0.0}; false -> cscale(1 / E, csub(ln(D1), ln(D0))) end end,
                        cuts([1 / T, root(H, 1), root(H, -1)]))).
root(H, S) -> if H > 4 -> (1 + S * math:sqrt(1 - 4 / H)) / 2; true -> -1.0 end.
cuts(L) -> lists:usort([0.0, 1.0] ++ [X || X <- L, X > 1.0e-12, X < 1 - 1.0e-12]).

%% box of masses 0, 1, 1, 1: one integration left; the pole at y = 1 / T is subtracted
w_box(S, T, H) ->
    %% the discriminant E^2 - 4 S vanishes at Ys; it is taken from the distance to them, the integrand is as 1 / sqrt there
    Ys = [(2 * Sg * math:sqrt(S) - S) / (H - S) || S > 0, Sg <- [1, -1]], Cs = cuts([root(H, 1), root(H, -1) | Ys]), J = fun(Y) -> inner(Y, S, H, Ys) end,
    case T > 1 of
        true -> Y0 = 1 / T, J0 = J(Y0),
                cadd(integral(fun(Y) -> E = 1 - Y * T, case abs(E) < 1.0e-10 of true -> ?O; false -> cscale(1 / E, csub(J(Y), J0)) end end, lists:usort([Y0 | Cs])),
                     cmul(J0, {-math:log(T - 1) / T, ?PI / T}));
        false -> integral(fun(Y) -> cscale(1 / (1 - Y * T), J(Y)) end, Cs)
    end.
inner(Y, S, H, Ys) ->
    E = S * (1 - Y) + H * Y, X = 1 - Y, D = case Ys of [Y1, Y2] -> (H - S) * (H - S) * (Y - Y1) * (Y - Y2); [] -> E * E - 4 * S end, R = math:sqrt(max(1.0e-18, abs(D))),
    case D < 0 of
        true -> {2 / R * (math:atan((2 * S * X - E) / R) + math:atan(E / R)), 0.0};
        false -> G = fun(Sg) -> Q = E + Sg * R, Rt = case abs(Q) < 1.0e-9 * (abs(E) + R) of true -> 2 / (E - Sg * R); false -> Q / (2 * S) end,
                                {math:log(max(1.0e-300, abs((X - Rt) / Rt))), if Rt > 0, Rt < X -> Sg * ?PI; true -> 0.0 end} end, cscale(1 / R, csub(G(1), G(-1)))
    end.

%% box of masses 0, 0, 1, 1 with the photon between the massless lines and H between the others: {pole, finite part}, on a path around the singular points
z_box(T, U, H) ->
    One = {1.0, 0.0}, Lg = fun({A, B} = Z) -> if A >= 0 -> clog(Z); true -> csub(clog({-A, -B}), {0.0, ?PI}) end end,
    F = fun(W) ->
                V = csub(One, W), C = csub(One, cscale(H, cmul(W, V))), A = csub(One, cscale(T, V)), B = csub(One, cscale(U, W)), [Lc, La, Lb] = [Lg(Y) || Y <- [C, A, B]],
                A1 = csub(C, A), B1 = csub(C, B), Det = csub(cmul(A, B1), cmul(B, A1)), L = cdiv(csub(cdiv(cadd(La, One), A), cdiv(cadd(Lb, One), B)), csub(B, A)),
                Ra = cdiv(cadd(A, A1), cmul(A, Det)), Rb = cdiv(cadd(B, B1), cmul(B, Det)), {cdiv(One, cmul(A, B)), cadd(L, csub(cmul(Ra, csub(Lc, La)), cmul(Rb, csub(Lc, Lb))))}
        end,
    Sg = lists:sort([{1 - 1 / T, -1} || T > 1] ++ [{1 / U, 1} || U > 1] ++ [{root(H, -1), 1} || H > 4] ++ [{root(H, 1), -1} || H > 4]),
    Path = case Sg of [] -> [?O, {0.47, 0.0}, {1.0, 0.0}]; _ -> detour([0.0] ++ [(X + Y) / 2 || {{X, _}, {Y, _}} <- pairs(Sg)] ++ [1.0], Sg) end,
    G = fun(J) -> csum([begin Dl = {X2 - X1, Y2 - Y1}, cmul(Dl, integral(fun(X) -> element(J, F(cadd(P1, cscale(X * (1 - 2.0e-13) + 1.0e-13, Dl)))) end, [0.0, 1.0])) end
                        || {{X1, Y1} = P1, {X2, Y2}} <- pairs(Path)]) end,
    I0 = G(1), {cscale(-1, I0), csub(G(2), I0)}.
detour([A, B | M], [{P, S} | L]) -> [{A, 0.0}, {P, S * 0.5 * min(P - A, B - P)} | detour([B | M], L)];
detour([A], []) -> [{A, 0.0}].
pairs([A, B | L]) -> [{A, B} | pairs([B | L])];
pairs(_) -> [].
clog({A, B}) -> {math:log(max(1.0e-300, A * A + B * B)) / 2, math:atan2(B, A)}.

%% tanh-sinh between neighbouring points
integral(F, L) -> csum([piece(F, A, B) || {A, B} <- pairs(L)]).
piece(F, A, B) ->
    H = 0.125,
    lists:foldl(fun(K, {R, I}) ->
                        U = K * H, Sh = ?PI / 2 * math:sinh(U), Q = 1 / (1 + math:exp(2 * abs(Sh))), W = H * ?PI * math:cosh(U) * Q * (1 - Q), X = if U < 0 -> A + (B - A) * Q; true -> B - (B - A) * Q end,
                        if W < 1.0e-17; X =< A; X >= B -> {R, I}; true -> {P, S} = F(X), {R + W * P * (B - A), I + W * S * (B - A)} end
                end, ?O, lists:seq(-28, 28)).

%% ---- the form factors printed in arXiv:hep-ph/0702115, eqs. for F_2, F_4, F_q3, F_va3 and F_3; its C_0 has the other sign ----

%% as amplitude/3
-spec printed(float(), float(), map()) -> {{complex(), complex()}, {complex(), complex()}}.
printed(S0, T0, O) ->
    #{mw := Mw, model := #{sw := Sw, cw := Cw, z := Z, h := H, fermions := Fs} = M} = input(O), {S, T} = {S0 / Mw / Mw, T0 / Mw / Mw}, U = H - S - T, S2 = Sw * Sw, {V, A} = {-0.5 + 2 * S2, -0.5},
    Fq = cscale(-1, f_q(S, H, M)), Fv = f_va(S, H, M),
    F4 = fun(G) -> csum([cscale(2 * Sw * N * Mf * (4 * Q * Q * S2 / S + G * Q * (I - 2 * Q * S2) / Cw / Cw / (Z - S)), f_4(S, H, Mf)) || {N, Q, I, Mf} <- Fs, Mf > 1.0e-5, Q /= 0]) end,
    F = fun(G, Left) -> list_to_tuple([cscale(-1 / S2 / S2, csum([Fq, cscale(G, Fv), F4(G), cscale(-G * G / 2 * Sw / math:pow(Cw, 3) * math:pow(Z, -1.5), f_2(S / Z, A1 / Z, B1 / Z, H / Z))]
                                                                 ++ [cscale(2, f_3(S, A1, B1, H, M)) || Left])) || {A1, B1} <- [{U, T}, {T, U}]]) end,
    {F(V + A, true), F(V - A, false)}.

db(S, H, M) -> csub(pq_loop64:b0(H, M), pq_loop64:b0(S, M)).
f_4(S, H, M) -> D = H - S, csum([cscale(2 * M / D - 0.5, pq_loop64:c0(S, H, M)), cscale(1 / D, csub({1.0, 0.0}, cscale(-S / D, db(S, H, M))))]).
f_q(S, H, #{sw := Sw}) -> D = H - S, cscale(2 * Sw * Sw * Sw, cadd(cscale(-2 / S * (4 - (H + 6) / D), pq_loop64:c0(S, H, 1.0)), cscale((H + 6) / D, cadd(cscale(1 / D, db(S, H, 1.0)), {1 / S, 0.0})))).
f_va(S, H, #{sw := Sw, cw := Cw, z := Z}) ->
    C2 = Cw * Cw, I = 1 / C2, C = cscale(-1, pq_loop64:c0(S, H, 1.0)), Db = db(S, H, 1.0), D = H - S,
    P1 = cadd(cscale(I - 6 - (I - 12 * C2) * Z / D, C), cscale(I / 2 - 1 + (I / 2 - 6 * C2) * Z / D, cadd(cscale(Z / D, Db), {1.0, 0.0}))),
    cscale(Sw, cadd(cscale(1 / (Z - S), P1), cscale(1 / D, csum([cscale(I - 2, C), cscale(Z / D * (6 * C2 - I / 2 + (1 - I / 2) * H / Z), Db), {1 - I / 2, 0.0}])))).
f_3(S, T, U, H, #{sw := Sw}) ->
    {Q, T2, U2} = {-S, -T, -U}, C = fun(K, X) -> cscale(-K, X) end,
    Br = csum([cscale((U2 + 1) * (Q * (U2 + 1) + H), w_box(S, U, H)), cscale((U2 + 1 + Q * T2) * H + 2 * Q * U2 + Q * (T2 - 1) * (T2 - 1), w_box(S, T, H)), C(2 * Q * Q, pq_loop64:c0(S, 1.0)),
               C((Q + H) * (Q + 2 * (U2 + 1)), pq_loop64:c0(S, H, 1.0)), C(Q * (T2 + H) + (U2 + 1) * (U2 - Q) + 2 * Q * U2 / (T2 + H), corner(T, H)), C(-(U2 + H) * (U2 + 1), corner(U, H)),
               C(Q + U2 + 1, li2(T)), C(U2 + 1, li2(U))]),
    cscale(Sw / 2, cadd(cscale(1 / (Q * U2 * U2), Br), cscale(2 / U2 / (T2 + H), csub(pq_loop64:b0(H, 1.0), mixed(T))))).
%% in units of MZ; without the factor in front
f_2(S, T, U, H) ->
    {Q, T2, U2} = {-S, -T, -U}, {_, D0} = z_box(T, U, H),
    %% the finite part of T C_0(0, 0, T; 0, 0, 1), its pole cancels against the box's
    C = fun(X) -> L = ln(1 - X), cadd(cscale(0.5, cmul(L, L)), cscale(-1, jump(X))) end,
    Cd = csum([cscale(-T2 * U2 - T2 - U2, D0), C(T), C(U)]),
    cscale(1 / (Q * U2), csum([cscale((1 + U2) / U2, Cd), cscale(-(1 + U2) * (H + U2) / U2, corner(U, H)), cscale(-(Q - U2 + 1 + Q / U2 + 2 * U2 / (T2 + H)), corner(T, H)),
                               cscale(-2 * Q / (T2 + H), csub(pq_loop64:b0(H, 1.0), mixed(T)))])).
%% Li2(x / (x - 1)) = - Li2(x) - ln^2(1 - x) / 2 with its imaginary part
jump(X) -> L = ln(1 - X), csub(cscale(-1, li2(X)), cscale(0.5, cmul(L, L))).
