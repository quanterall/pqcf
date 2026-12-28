#!/usr/bin/env escript
%% A light fermion pair, a Higgs boson and a Z boson, https://arxiv.org/abs/hep-ph/0506120: e- e+ -> Z H at one loop, hard photons in e- e+ -> H Z and Z Z,
%% the decay H -> f fbar Z at one loop, its hard photons, and H -> 4 mu at lowest order.
%%   rebar3 compile && escript comparison/sanc/ffbb.escript [Part]
%% Part: loops, photons, decay, alpha, hard, four, or all (default). photons needs the Rust library.
main(Args) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), "sanc"), [binary]), {module, M} = code:load_binary(M, "", Bin),
    Part = case Args of [P | _] -> P; [] -> "all" end, [part(X) || X <- ["loops", "photons", "decay", "alpha", "hard", "four"], Part =:= "all" orelse Part =:= X].

%% at most 8 jobs at a time, results in order
pmap(F, L) -> Me = self(), run(F, Me, lists:enumerate(L), 0, #{}, length(L)).
run(_, _, [], 0, Acc, N) -> [maps:get(I, Acc) || I <- lists:seq(1, N)];
run(F, Me, [{I, X} | T], K, Acc, N) when K < 8 -> spawn_link(fun() -> Me ! {done, I, F(X)} end), run(F, Me, T, K + 1, Acc, N);
run(F, Me, T, K, Acc, N) -> receive {done, I, V} -> run(F, Me, T, K - 1, Acc#{I => V}, N) end.

f(X, 0) -> integer_to_list(round(X));
f(X, D) -> [if X < 0 -> "−"; true -> "" end, io_lib:format("~.*f", [D, abs(float(X))])].
rel(A, B) -> f(1.0e5 * (A / B - 1), 1).

%% table 1: the parameters of Denner et al. (1992); MZ and the masses of the u and d quarks are inferred from the printed W masses
denner(Mh) ->
    #{alpha => 1 / 137.0359895, mz => 91.175, mw => maps:get(Mh, #{100 => 80.231815, 300 => 80.159313, 800 => 80.081409}), mh => float(Mh), me => 0.51099906e-3, mmu => 0.10565839, mtau => 1.7841,
      mu => 0.046, md => 0.046, mc => 1.5, ms => 0.15, mb => 4.5, mt => 140.0}.
%% the paper's own input
own(Mh) -> #{alpha => 1 / 137.03599911, mw => 80.403, mz => 91.1876, gz => 2.4952, mh => Mh, me => 0.51099892e-3, mmu => 0.105658369, mtau => 1.77699, mu => 0.062, md => 0.083, ms => 0.215, mc => 1.5, mb => 4.7, mt => 174.2, gmu => 1.16637e-5}.
%% CompHEP: the electric charge 0.31345 and sin theta_W = 0.48076, fitted to the ten Born cross sections
comphep() -> (own(130.0))#{alpha => 0.31345 * 0.31345 / (4 * math:pi()), mw => 91.1876 * math:sqrt(1 - 0.48076 * 0.48076)}.

part("loops") ->
    G = 1.16637e-5, Al = 1 / 137.0359895,
    sanc:table("The mass of the W boson from the Fermi constant, GeV", ["MH, GeV", "printed", "PQCF", "with MZ = 91.177 and mu = md = 0.041"],
        [begin
             W = fun(P0) -> lists:foldl(fun(_, Mw) ->
                                                #{mz := Mz} = P = P0#{mw => Mw}, {_, D} = pq_ew:delta_r(pq_ew:model(P)), A = math:pi() * Al / (math:sqrt(2) * G * (1 - D * Al / (4 * math:pi()))),
                                                Mz * math:sqrt((1 + math:sqrt(1 - 4 * A / Mz / Mz)) / 2) end, 80.2, lists:seq(1, 12)) end,
             [f(H, 0), f(maps:get(mw, denner(H)), 6), f(W(denner(H)), 6), f(W((denner(H))#{mz => 91.177, mu => 0.041, md => 0.041}), 6)] end || H <- [100, 300, 800]]),
    T = [{500, 100, "4.1524", "4.15239", 4.15239}, {500, 300, "6.9017", "6.90166", 6.90166}, {1000, 100, "−2.1656", "−2.16561", -2.16560}, {1000, 300, "−2.4995", "−2.49949", -2.49949},
         {1000, 800, "26.1094", "26.10942", 26.10942}, {2000, 100, "−11.5414", "−11.54131", -11.54136}, {2000, 300, "−12.8226", "−12.82256", -12.82256}, {2000, 800, "11.2468", "11.24680", 11.24680}],
    sanc:table("e⁻e⁺ → ZH: correction without photons of the electron line, per cent", ["√s, GeV", "MH, GeV", "Denner et al.", "Grace-Loop", "SANC", "PQCF", "PQCF − SANC"],
        pmap(fun({E, H, A, B, V}) -> X = pq_ee_weak:delta(higgs_z, E, {0, 0}, #{parameters => denner(H)}), [f(E, 0), f(H, 0), A, B, f(V, 5), f(X, 5), f(X - V, 5)] end, T));
part("photons") ->
    P = comphep(), Es = [250, 300, 500, 1000, 2000],
    Bh = [0.21984, 0.17454, 0.056890, 0.012898, 0.0031322], Bz = [1.0758, 0.82971, 0.40644, 0.14815, 0.049760], Hh = [0.080309, 0.091168, 0.043650, 0.013246, 0.0040293], Hz = [0.52262, 0.46800, 0.29114, 0.13375, 0.54563],
    Ch = ["0.080306(2)", "0.091168(2)", "0.043651(1)", "0.013242(3)", "0.0040287(4)"], Cz = ["0.52258(2)", "0.46801(1)", "0.29111(2)", "0.13374(1)", "0.54563(6)"],
    Born = fun(Pr, E) -> pq_ee_born:total(Pr, float(E), {0, 0}, #{parameters => P}) end,
    Hard = fun(Pr) -> [pq_ee_hard:total(Pr, float(E), {0, 0}, #{omega => 1.0, parameters => P, points => case Pr of z_z -> 200000; _ -> 50000 end, backend => rust}) || E <- Es] end,
    sanc:table("e⁻e⁺ → HZ, pb", ["√s, GeV", "lowest order", "PQCF", "photon above 1 GeV, SANC", "CompHEP", "PQCF, formula", "PQCF, Monte Carlo"],
        [[f(E, 0), f(B, 6), f(Born(higgs_z, E), 6), f(H, 7), C, f(radiation(E, P), 7), sanc:e(V, D, 5)] || {{E, B, H}, C, {V, D}} <- lists:zip3(lists:zip3(Es, Bh, Hh), Ch, Hard(higgs_z))]),
    sanc:table("e⁻e⁺ → ZZ, pb", ["√s, GeV", "lowest order", "PQCF", "photon above 1 GeV, SANC", "CompHEP", "PQCF, Monte Carlo"],
        [[f(E, 0), f(B, 6), f(Born(z_z, E), 6), f(H, 5), C, sanc:e(V, D, 5)] || {{E, B, H}, C, {V, D}} <- lists:zip3(lists:zip3(Es, Bz, Hz), Cz, Hard(z_z))]);
part("decay") ->
    Rs = [1.0, 3.0, 10.0, 38.0],
    T = [{electron, 0.9, [{0.04760, 0.54806, 10.5123}, {0.04910, 0.10413, 1.12053}, {0.06596, 0.07078, 0.07301}, {0.09604, 0.09875, 0.02829}]},
         {electron, 0.5, [{0.18725, 0.53457, 1.85478}, {0.18788, 0.22763, 0.21159}, {0.19473, 0.20006, 0.02737}, {0.09768, 0.10044, 0.02823}]},
         {electron, 0.0, [{0.24960, 0.52882, 1.11867}, {0.24983, 0.28303, 0.13289}, {0.25221, 0.25801, 0.02296}, {0.09842, 0.10120, 0.02820}]},
         {muon, 0.9, [{0.05533, 0.54441, 8.84841}, {0.04996, 0.10480, 1.09749}, {0.06602, 0.07081, 0.07266}, {0.09603, 0.09875, 0.02829}]},
         {muon, 0.5, [{0.18573, 0.52538, 1.82862}, {0.18770, 0.22739, 0.21144}, {0.19470, 0.20003, 0.02740}, {0.09768, 0.10044, 0.02823}]},
         {muon, 0.0, [{0.24395, 0.51713, 1.11982}, {0.24919, 0.28238, 0.13317}, {0.25214, 0.25795, 0.02303}, {0.09842, 0.10044, 0.02823}]}],
    In = fun(L) -> pq_h_ffz:input(#{parameters => own(130.0), lepton => L}) end,
    double(T, Rs, In, "H → f anti-f Z, MH = 130 GeV, Fermi constant: d²Γ/ds dcos θ in 10⁻⁸/GeV"),
    sanc:table("What the correction for electrons is made of", ["√s, GeV", "cos θ", "all loops", "square of the photon exchange", "photons", "sum"],
        [begin #{weak := W, photon_square := Sq, qed := Q} = pq_h_ffz:double(R, C, In(electron)), [f(R, 0), f(C, 1), f(W, 5), f(Sq, 5), f(Q, 5), f(W + Q, 5)] end || R <- Rs, C <- [0.0, 0.9]]),
    S = [{electron, ["3.330", "3.345", "3.511", "1.949"], ["10.73", "4.186", "3.618", "2.004"], ["2.224", "0.252", "0.030", "0.028"]}, {muon, ["3.327", "3.344", "3.511", "1.949"], ["10.57", "4.184", "3.617", "2.004"], ["2.176", "0.251", "0.030", "0.028"]}],
    sanc:table("Over all angles: dΓ/ds in 10⁻⁹/GeV", ["lepton", "√s, GeV", "lowest order", "PQCF", "one loop", "PQCF", "correction", "PQCF"],
        [begin #{born := B, one_loop := O, delta := D} = pq_h_ffz:single(R, In(L)), [atom_to_list(L), f(R, 0), A1, f(1.0e9 * B, 3), A2, f(1.0e9 * O, 3), A3, f(D, 3)] end || {L, X1, X2, X3} <- S, {R, {A1, A2, A3}} <- lists:zip(Rs, lists:zip3(X1, X2, X3))]),
    #{born := B, one_loop := O, delta := D} = pq_h_ffz:width(In(muon)),
    sanc:table("Γ(H → μ⁻μ⁺Z), 10⁻⁶ GeV", ["", "published", "PQCF"], [["lowest order", "5.592", f(1.0e6 * B, 4)], ["one loop", "5.774", f(1.0e6 * O, 4)], ["correction, per cent", "3.2", f(100 * D, 3)]]);
part("alpha") ->
    T = [{electron, 0.9, [{0.02019, 0.21060, 9.43022}, {0.02144, 0.04321, 1.01508}, {0.03505, 0.03874, 0.10537}, {0.04261, 0.04602, 0.07984}]},
         {electron, 0.5, [{0.07914, 0.21495, 1.71589}, {0.07964, 0.09898, 0.24281}, {0.08478, 0.09150, 0.07922}, {0.04353, 0.04701, 0.07976}]},
         {electron, 0.0, [{0.10546, 0.21695, 1.05716}, {0.10562, 0.12394, 0.17343}, {0.10698, 0.11510, 0.07586}, {0.04394, 0.04745, 0.07972}]}],
    double(T, [1.0, 3.0, 10.0, 28.0], fun(L) -> pq_h_ffz:input(#{parameters => own(120.0), lepton => L, scheme => alpha0}) end, "H → e⁻e⁺Z, MH = 120 GeV, α(0): d²Γ/ds dcos θ in 10⁻⁸/GeV");
part("hard") ->
    T = [{electron, {omega, 0.1}, 57.456, "55.3(5)"}, {electron, 1, 17.982, "17.96(1)"}, {electron, 2, 13.094, "13.10(1)"}, {electron, 3, 10.395, "10.39(1)"}, {electron, 5, 7.2097, "7.198(5)"}, {electron, 10, 3.4621, "3.458(2)"},
         {muon, {omega, 0.1}, 18.917, "18.91(1)"}, {muon, 1, 9.6862, "9.678(7)"}, {muon, 2, 6.8385, "6.837(5)"}, {muon, 3, 5.3224, "5.323(4)"}, {muon, 5, 3.5885, "3.586(3)"}, {muon, 10, 1.6396, "1.646(1)"},
         {tau, {omega, 0.1}, 5.9714, "5.983(4)"}, {tau, 2, 5.0085, "5.016(4)"}, {tau, 3, 2.9539, "2.959(2)"}, {tau, 5, 1.7377, "1.741(1)"}, {tau, 10, 0.68272, "0.6832(5)"}],
    sanc:table("H → f anti-f Z γ with a least mass of anti-f and the photon: Γ in 10⁻⁷ GeV", ["lepton", "least mass, GeV", "SANC", "CompHEP", "PQCF", "PQCF/SANC − 1, 10⁻⁵"],
        [begin X = 1.0e7 * pq_h_ffz:hard(Cut, pq_h_ffz:input(#{parameters => comphep(), scheme => alpha0, lepton => L})),
             [atom_to_list(L), case Cut of {omega, _} -> "photon energy 0.1"; _ -> f(Cut, 0) end, f(V, 4), C, f(X, 4), rel(X, V)] end || {L, Cut, V, C} <- T]);
part("four") ->
    %% ResAppr.eps: heights of the three curves; the frame's lower and upper edge, 0.1473 and 0.8500, are 1e-9 and 1e-2 GeV
    Y = curves(), Val = fun(H) -> math:pow(10, (H - 0.1473) * 7 / (0.85 - 0.1473) - 9) end,
    V = fun(K, H) -> pq_h_ffz:four(K, pq_h_ffz:input(#{parameters => own(H), scheme => alpha0})) end,
    C = fun(0, _) -> ["", "", ""]; (H, X) when X == 0 -> [io_lib:format("~.3e", [Val(H)]), "", ""]; (H, X) -> P = Val(H), [io_lib:format("~.3e", [P]), io_lib:format("~.3e", [X]), f(100 * (X / P - 1), 1)] end,
    sanc:table("H → 4μ at lowest order with α(0), GeV: curves of the figure, PQCF and the difference in per cent", ["MH, GeV", "all", "PQCF", "%", "one resonance", "PQCF", "%", "two resonances", "PQCF", "%"],
        pmap(fun({M, A, B, D}) -> [f(M, 0)] ++ C(A, V(complete, M)) ++ C(B, V(single, M)) ++ C(D, V(double, M)) end, Y)).

%% {MH, solid, dash-dotted, dashed}
curves() -> [{110.0, 0.2571, 0.2375, 0}, {120.0, 0.3226, 0.3163, 0}, {130.0, 0.3773, 0.3751, 0}, {140.0, 0.4231, 0.4228, 0}, {150.0, 0.4637, 0.4645, 0.2270}, {160.0, 0.5023, 0.5050, 0.3591}, {170.0, 0.5437, 0.5583, 0.5016}, {180.0, 0.6060, 0.6329, 0.5989}, {190.0, 0.6820, 0.7130, 0.6835}, {200.0, 0.7048, 0.7360, 0.7068}, {220.0, 0.7304, 0.7614, 0.7320}, {240.0, 0.7490, 0.7799, 0.7504}, {256.0, 0.7617, 0.7925, 0.7630}].

double(T, Rs, In, Title) ->
    sanc:table(Title, ["lepton", "cos θ", "√s, GeV", "lowest order", "PQCF", "one loop", "PQCF", "correction", "PQCF"],
        [begin #{born := B, one_loop := O, delta := D} = pq_h_ffz:double(R, C, In(L)), [atom_to_list(L), f(C, 1), f(R, 0), f(B0, 5), f(1.0e8 * B, 5), f(O0, 5), f(1.0e8 * O, 5), f(D0, 5), f(D, 5)] end
         || {L, C, Vs} <- T, {R, {B0, O0, D0}} <- lists:zip(Rs, Vs)]).

%% photons above 1 GeV in e- e+ -> H Z: alpha/pi (s^2 + s'^2)/(s^2 (s - s')) (log(s/me^2) - 1) sigma(s') over s'
radiation(E, #{alpha := Al, me := Me, mz := Mz, mh := Mh} = P) ->
    S = float(E * E), Lo = (Mz + Mh) * (Mz + Mh), Hi = S - 2 * E, Mid = (Lo + Hi) / 2, Lg = math:log((S - Mid) / (S - Hi)), G = pq_top_gluon:legendre(24),
    F = fun(X) -> Al / math:pi() * (S * S + X * X) / (S * S * (S - X)) * (math:log(S / Me / Me) - 1) * pq_ee_born:total(higgs_z, math:sqrt(X), {0, 0}, #{parameters => P}) end,
    % evenly in the root of the distance to the threshold, relative to its size, then in log(s - s')
    lists:sum([begin D = (S - Hi) * math:exp(Lg * (1 + Z) / 2), W / 2 * Lg * D * F(S - D) end || {Z, W} <- G])
        + lists:sum([begin L1 = math:log((Mid - Lo + 1000) / 1000), U = (1 + Z) / 2, D = 1000 * (math:exp(L1 * U * U) - 1), W * U * L1 * (D + 1000) * F(Lo + D) end || {Z, W} <- G]).
