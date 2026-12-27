%% pq_ee_hard: soft and collinear limits against pq_ee_born, gauge invariance, helicity flips, published values.
-module(pq_ee_hard_tests).
-include_lib("eunit/include/eunit.hrl").

near({V, D}, W, Rel) -> ?assert(abs(V - W) < 4 * D + Rel * abs(W)), ?assert(D < 0.03 * abs(W)).

%% the squared amplitudes vanish when a photon's polarisation is replaced by its momentum
gauge_invariance_test() ->
    E = 100.0, M = 0.5, P = math:sqrt(E * E - M * M), K = {30.0, 18.0, 0.0, 24.0},
    % a pair of leptons of mass M recoiling against K, in the plane x z and out of it
    P3 = {_, X, Y, Z} = lepton(200.0, K, M, {0.48, 0.6, 0.64}), P4 = sub(sub({200.0, 0.0, 0.0, 0.0}, K), P3),
    ?assert(abs(mass2(P4) - M * M) < 1.0e-6), ?assert(X * X + Y * Y + Z * Z > 1.0),
    G = #{couplings => {-0.6, 0.5}, mz => 91.0, gz => 2.5}, P1 = {E, 0.0, 0.0, P}, P2 = {E, 0.0, 0.0, -P},
    Sq = fun(Proc, Es) -> pq_ee_four:squared(Proc, {{P1, M, mdot(P1, K)}, {P2, M, mdot(P2, K)}, {P3, M, mdot(P3, K)}, {P4, M, mdot(P4, K)}, {K, Es}}, G) end,
    N = {1.0, 0.6, 0.0, 0.8},                               % K / 30
    [begin
         A = sum4(Sq(Proc, [{0.0, 0.8, 0.0, -0.6}, {0.0, 0.0, 1.0, 0.0}])), B = sum4(Sq(Proc, [N, N])), ?assert(A > 0), ?assert(B < 1.0e-20 * A)
     end || Proc <- [pair, bhabha, moller, exchange, anti_exchange]].

%% as omega goes down the cross section grows by the soft photon factor times the Born one:
%% d sigma / d log omega = (2 alpha / pi)(log(s / me^2) - 1) sigma_born for radiation from the beams only
soft_test_() ->
    {timeout, 120, fun() ->
        P = #{alpha := Al, me := Me} = pq_ee_hard:parameters(), E = 250.0,
        F = 2 * Al / math:pi() * (2 * math:log(E / Me) - 1) * math:log(2.0),
        [begin
             #{'-+' := {A, Da}} = pq_ee_hard:helicity_totals(Pr, E, #{omega => 1.0e-4, points => N, parameters => P}),
             #{'-+' := {B, Db}} = pq_ee_hard:helicity_totals(Pr, E, #{omega => 2.0e-4, points => N, parameters => P}),
             #{'-+' := S} = pq_ee_born:helicity_totals(Pr, E, #{}),
             ?assert(abs((A - B) / (F * S) - 1) < 0.01 + 4 * (Da + Db) / (F * S))
         end || {Pr, N} <- [{higgs_z, 4000}, {z_z, 1500}]]
    end}.

%% equal helicities: a beam electron flips its helicity by radiating the fraction x of its energy with the probability
%% alpha x d x / (2 pi), so sigma(--) = alpha / (2 pi) int x (sigma(-+) + sigma(+-))((1 - x) s) d x
helicity_flip_test_() ->
    {timeout, 120, fun() ->
        P = #{alpha := Al, mz := Mz, mh := Mh} = pq_ee_hard:parameters(), E = 500.0, W0 = 5.0,
        X0 = 2 * W0 / E, X1 = 1 - math:pow((Mz + Mh) / E, 2), N = 400, H = (X1 - X0) / N,
        F = fun(X) -> #{'-+' := A, '+-' := B} = pq_ee_born:helicity_totals(higgs_z, E * math:sqrt(1 - X), #{}), X * (A + B) end,
        Want = Al / (2 * math:pi()) * H * lists:sum([F(X0 + (J + 0.5) * H) || J <- lists:seq(0, N - 1)]),
        #{'--' := A, '++' := B} = pq_ee_hard:helicity_totals(higgs_z, E, #{omega => W0, points => 6000, parameters => P}),
        near(A, Want, 0.002), near(B, Want, 0.002)
    end}.

%% published values, pb: SANC's papers and the CalcHEP and WHIZARD numbers in them (comparison/ee/README.md)
published_test_() ->
    A = #{alpha => 1 / 137.03599976, mw => 80.4514958, mz => 91.1876, gz => 2.49977, mh => 125.0, me => 0.51099907e-3},
    B = pq_ee_hard:parameters(), U = {0, 0}, W = 1.0e-4 * 125,
    {inparallel, 2,
     [{timeout, 300, fun() -> near(pq_ee_hard:total(Pr, 250.0, Pol, O#{parameters => P}), V, 0.002) end}
      || {Pr, Pol, O, P, V} <- [{higgs_z, U, #{omega => 1.0, points => 4000}, A, 82.0e-3},
                                {z_z, {-1, 1}, #{omega => W, points => 1500}, B, 2.7742},
                                {gamma_z, {-1, 1}, #{omega => W, points => 8000}, A, 110.09},
                                {gamma_gamma, U, #{omega => W, points => 12000, cos_max => 0.9}, B, 4.465},
                                {{pair, muon}, {-1, 1}, #{omega => W, points => 12000}, A#{mz => 91.1867}, 11.263},
                                {bhabha, U, #{omega => 1.0, points => 12000, cos_max => 0.9}, A#{mz => 91.1867}, 48.64},
                                {moller, U, #{omega => W, points => 12000, cos_max => 0.9}, B, 170.12}]]}.

refused_test() ->
    ?assertError({pq_ee_hard, {divergent_without_cut, bhabha}}, pq_ee_hard:total(bhabha, 250, {0, 0}, #{omega => 1})),
    ?assertError({pq_ee_hard, {omega, 200}}, pq_ee_hard:total(higgs_z, 250, {0, 0}, #{omega => 200})).

sum4({A, B, C, D}) -> A + B + C + D.
mdot({A, B, C, D}, {A1, B1, C1, D1}) -> A * A1 - B * B1 - C * C1 - D * D1.
mass2(P) -> mdot(P, P).
sub({A, B, C, D}, {A1, B1, C1, D1}) -> {A - A1, B - B1, C - C1, D - D1}.
%% the lepton of the pair recoiling against K, along the unit vector N in the pair's rest frame
lepton(Rs, K, M, {Nx, Ny, Nz}) ->
    Q = {Q0, Qx, Qy, Qz} = sub({Rs, 0.0, 0.0, 0.0}, K), S = math:sqrt(mass2(Q)), E = S / 2, P = math:sqrt(E * E - M * M),
    {X, Y, Z} = {P * Nx, P * Ny, P * Nz}, Qp = Qx * X + Qy * Y + Qz * Z, T = (Q0 * E + Qp) / S, F = (E + T) / (Q0 + S),
    {T, X + F * Qx, Y + F * Qy, Z + F * Qz}.

%% the Rust kernel takes the same points through the same formulas
rust_test_() ->
    {timeout, 120, fun() ->
        case code:ensure_loaded(pq_nif) =:= {module, pq_nif} andalso (catch pq_nif:ee_hard_sum(3, [], [], 0)) of
            {'EXIT', {nif_not_loaded, _}} -> ok;
            _ ->
                [begin
                     O = #{omega => 0.05, points => 400, copies => 2, cos_max => C},
                     [R, S] = [pq_ee_hard:helicity_totals(Pr, E, O#{backend => B}) || B <- [rust, erlang]],
                     [begin {V, _} = maps:get(K, R), {W, _} = maps:get(K, S), ?assert(abs(V - W) < 1.0e-9 * W) end || K <- ['--', '-+', '+-', '++']]
                 end || {Pr, C} <- [{{pair, muon}, 1.0}, {bhabha, 0.9}, {moller, 0.9}, {higgs_z, 1.0}, {z_z, 1.0}, {gamma_z, 0.9}, {gamma_gamma, 0.9}, {{exchange, muon}, 0.9}, {{exchange, antimuon}, 0.9}], E <- [250.0, 1000.0]]
        end
    end}.

%% arXiv:2112.09361, mu- e- and mu+ e- at 250 GeV with a photon above 12.5 MeV
exchange_test_() ->
    {timeout, 120, fun() ->
        P = maps:merge(pq_ee_hard:parameters(), #{alpha => 1 / 137.035999084, mz => 91.1876, mw => 80.379, gz => 2.4952, me => 0.51099895e-3}),
        [begin
             H = pq_ee_hard:helicity_totals({exchange, Mu}, 250, #{omega => 0.0125, cos_max => 0.9, points => 20000, parameters => P}), {V, D} = maps:get(K, H),
             ?assert(abs(V - X) < 4 * D + 0.02), ?assert(D < 0.02 * X)
         end || {Mu, K, X} <- [{muon, '--', 157.64}, {muon, '-+', 56.52}, {antimuon, '-+', 112.12}, {antimuon, '--', 77.27}]]
    end}.
