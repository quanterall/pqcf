#!/usr/bin/env escript
%% Radiative corrections to neutrino deep inelastic scattering, https://arxiv.org/abs/hep-ph/0407203. Needs the Rust library.
%%   rebar3 compile && escript comparison/sanc/nu_dis.escript [Part] [Points]
%% Part: photons, powers, sums, logs, couplings, figures, scheme, or all (default); Points: a factor for the number of Monte Carlo points (default 1).
main(Args) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), "sanc"), [binary]), {module, M} = code:load_binary(M, "", Bin),
    {Part, K} = case Args of [P, X | _] -> {P, sanc:num(X)}; [P] -> {P, 1}; [] -> {"all", 1} end,
    [part(X, K) || X <- ["photons", "powers", "sums", "logs", "couplings", "figures", "scheme"], Part =:= "all" orelse Part =:= X].

f(X, D) -> [case X < 0 of true -> "−"; false -> "" end, lists:flatten(io_lib:format("~.*f", [D, abs(float(X))]))].
par(F, L) -> Me = self(), [receive {P, X} -> X end || P <- [spawn_link(fun() -> Me ! {self(), F(X)} end) || X <- L]].

name({cc, nu}, Q) when Q < 0 -> "ν d → μ⁻ u";
name({cc, nu}, _) -> "ν q → μ⁻ q′";
name({cc, antinu}, Q) when Q > 0 -> "anti-ν u → μ⁺ d";
name({cc, antinu}, _) -> "anti-ν q → μ⁺ q′".

%% at s = 0.001 MW^2 and masses of 10^-4 MW
part("photons", K) ->
    R = par(fun({Pr, Q, Y}) -> {Pr, Q, Y, pq_nu_dis:diagrams(Pr, #{y => Y, q => Q}, #{points => round(400000 * K)})} end,
            [{Pr, Q, Y} || {Pr, Q} <- [{{cc, nu}, -1 / 3}, {{cc, antinu}, 2 / 3}, {{cc, nu}, 0}, {{cc, antinu}, 0}], Y <- [0.1, 0.3, 0.5, 0.7, 0.9]]),
    sanc:table("Charged current: diagrams and photons against the paper's sum", ["", "Q₁", "y", "PQCF", "paper", "difference"],
        [[name(Pr, Q), charge(Q), f(Y, 1), f(T, 3), f(P, 3), f(T - P, 3)] || {Pr, Q, Y, #{total := T, par := Par}} <- R, P <- [pq_nu_dis:closed(Pr, Par, none)]]),
    sanc:table("Charged current: the parts, PQCF minus the paper's printed formulas", ["", "Q₁", "y", "virtual", "soft", "hard", "3 ζ₂ Q₁"],
        [[name(Pr, Q), charge(Q), f(Y, 1), f(V - Vp - W, 3), f(S - Sp, 3), f(H - Hp, 3), case Pr of {_, nu} -> "—"; _ -> f(pq_nu_dis:misprint(Q), 3) end]
         || {Pr, Q, Y, #{virtual := V, soft := S, hard := H, par := Par}} <- R, Q /= 0, {Vp, Sp, Hp} <- [pq_nu_dis:parts(Pr, Par)], W <- [case Pr of {_, nu} -> 0; _ -> pq_nu_dis:misprint(Q) end]]),
    N = par(fun({Nu, Q, Y}) -> {Nu, Q, Y, pq_nu_dis:diagrams({nc, Nu}, #{y => Y, q => Q}, #{points => round(400000 * K)})} end, [{Nu, 2 / 3, Y} || Nu <- [nu, antinu], Y <- [0.1, 0.5, 0.9]]),
    sanc:table("Neutral current, ν u → ν u: photons and the quark's vertex against the paper's sum", ["quark", "y", "PQCF", "paper", "difference"],
        [[case Nu of nu -> "left-handed"; _ -> "right-handed" end, f(Y, 1), f(T, 4), f(P, 4), f(T - P, 4)]
         || {Nu, _, Y, #{total := T, par := Par}} <- N, {Gl, Gr} <- [case Nu of nu -> {1, 0}; _ -> {0, 1} end], P <- [pq_nu_dis:closed({nc, nu}, Par#{gl => Gl, gr => Gr}, none)]]);
part("powers", K) ->
    Pr = {cc, antinu},
    sanc:table("Terms the paper leaves out: anti-ν u → μ⁺ d at y = 0.9, where the lowest order has the factor (1 − y)² = 0.01", ["s / M_W²", "m² / s", "PQCF minus paper"],
        [[S, R, sanc:e(T - pq_nu_dis:closed(Pr, P, none), E, 2)]
         || {S, R, X, M} <- [{"0.003", "3 · 10⁻⁶", 3.0e-3, 100000000}, {"0.001", "10⁻⁵", 1.0e-3, 100000000}, {"0.001", "10⁻⁴", 1.0e-3, 10000000}, {"0.0002", "10⁻⁵", 2.0e-4, 500000000}],
            #{total := T, par := P, error := E} <- [pq_nu_dis:diagrams(Pr, #{y => 0.9, q => 2 / 3}, #{s => X, mass => {1, M}, points => round(2000000 * K)})]]);
part("sums", _) ->
    B = #{s => 30.0, z => 8315.18, quark => 0.0049, lepton => 0.01, m2 => 0.0025, la => 1.0e-18, wm => 1.0e-5, gl => -0.35, gr => 0.15},
    sanc:table("Virtual, soft and hard part against the paper's sum", ["", "largest difference for 0 < y < 1, −1 ≤ Q₁ ≤ 1", "with the virtual part as printed"],
        [[T, io_lib:format("~.2e", [lists:max([abs(D(Q, Y)) || {Q, Y} <- Ps])]), case Pr of {cc, antinu} -> "3 ζ₂ Q₁ = π² Q₁ / 2"; _ -> "the same" end]
         || {T, Pr} <- [{"ν, charged current", {cc, nu}}, {"anti-ν, charged current", {cc, antinu}}, {"ν, neutral current", {nc, nu}}, {"anti-ν, neutral current", {nc, antinu}}],
            Ps <- [[{Q / 3, Y / 20} || Q <- lists:seq(-3, 3), Y <- lists:seq(1, 19)]],
            D <- [fun(Q, Y) -> Par = B#{q => Q, y => Y}, {V, S, H} = pq_nu_dis:parts(Pr, Par), V + S + H - pq_nu_dis:closed(Pr, Par, none) end]]);
part("logs", _) ->
    sanc:table("Leading logarithms: coefficient of (α L / 2π)², convolution against the paper", ["y", "ν", "paper", "anti-ν", "paper", "−2 ln y ln(1−y)"],
        [[f(Y, 1), f(pq_nu_dis:radiator(2, nu, Y), 6), f(pq_nu_dis:leading(2, nu, Y), 6), f(pq_nu_dis:radiator(2, antinu, Y), 6), f(pq_nu_dis:leading(2, {printed, antinu}, Y), 6), f(-2 * math:log(Y) * math:log(1 - Y), 6)]
         || Y <- [0.1, 0.3, 0.5, 0.7, 0.9]]),
    X = 1 / 137.036 / 2 / math:pi() * math:log(75.0 / 0.0111637),
    io:format("~nThe missing term is at most ~.4f % of the cross section (y = 1/2, x = 1/2, 80 GeV).~n", [100 * X * X * 2 * math:log(2) * math:log(2)]);
part("couplings", _) ->
    O = pq_nu_dis:input(#{}), K = 1 / 137.03599976 / 4 / math:pi() / maps:get(sw2, O),
    sanc:table("ρ and κ of the neutral current", ["quark", "Q², GeV²", "ρ − 1, PQCF", "paper", "κ − 1, PQCF", "paper"],
        [[N, integer_to_list(Q2), f(K * R, 5), f(K * Rp, 5), f(K * Ka, 5), f(K * Kp, 5)]
         || {N, Q, I} <- [{"u", 2 / 3, 0.5}, {"d", -1 / 3, -0.5}], Q2 <- [2, 10, 50], {R, Ka, _} <- [pq_nu_dis:neutral(Q2, {Q, I}, O)], {Rp, Kp} <- [pq_nu_dis:neutral_closed(Q2, {Q, I}, O)]]);
part("figures", _) ->
    #{sw2 := S2, mw := W, mz := Z} = pq_nu_dis:input(#{}), Al = math:sqrt(2) * 1.16639e-5 * W * W * S2 / math:pi(), Mm = 0.105658357, S = fun(X) -> 2 * 0.938271998 * 80 * X end,
    D = fun({Pr, X, Y, V}) -> {Q, I} = case Pr of {cc, _} -> {-1 / 3, 0}; _ -> {2 / 3, 0.5} end, Q2 = S(X) * Y,
                              P = pq_nu_dis:percent(Pr, #{s => S(X), y => Y, z => Z * Z, quark => 0.066 * 0.066, lepton => Mm * Mm, q => Q}, #{alpha => Al, i3 => I, q2 => Q2}), {Pr, X, Y, V, P} end,
    [sanc:table(T, ["y", "x = 0.1", "paper", "x = 0.5", "paper", "x = 0.9", "paper"],
         [[f(Y, 4) | lists:append([[f(P, 2), f(V, 2)] || {_, _, _, V, P} <- [D({Pr, X, Y, V}) || {X, V} <- lists:zip([0.1, 0.5, 0.9], Vs)]])] || {Y, Vs} <- L])
     || {T, Pr, L} <- [{"Figure 2, ν d → μ⁻ u at 80 GeV, %", {cc, nu}, [{0.1594, [0.519, -0.292, -0.588]}, {0.2637, [1.368, 0.750, 0.526]}, {0.4715, [2.355, 1.991, 1.857]}, {0.6796, [3.043, 2.881, 2.823]}, {0.8876, [3.727, 3.851, 3.896]}, {0.9830, [4.013, 4.525, 4.711]}]},
                       {"Figure 1, ν u → ν u at 80 GeV, %", {nc, nu}, [{0.1595, [-1.861, -1.796, -1.765]}, {0.2636, [-2.166, -2.081, -2.041]}, {0.4717, [-2.687, -2.570, -2.515]}, {0.6796, [-3.063, -2.918, -2.853]}, {0.8875, [-3.262, -3.100, -3.028]}, {0.9830, [-3.289, -3.122, -3.049]}]}]];
part("scheme", _) ->
    #{ew := Ew} = pq_nu_dis:input(#{}), {_, Dr} = pq_ew:delta_r(Ew), Two = 2 * Dr / 137.03599976 / 4 / math:pi(),
    sanc:table("Corrections of the cross sections at 80 GeV, α(0) scheme minus Fermi constant", ["", "neutral current", "charged current"],
        [["paper, table 1", f(-0.05816 - 0.00071, 4), f(-0.03743 + -0.02315, 4)], ["hep-ph/0310364, table 1, the same cut", f(0.0589 - 0.0011, 4), f(0.0842 - 0.0272, 4)], ["PQCF, 2 Δr", f(Two, 4), f(Two, 4)]]),
    T = [{"(0,1), Fermi constant", -0.00291, -0.02147, 0.31006, 0.27094, -0.01130, -0.00737}, {"(1,1), Fermi constant", 0.00071, -0.02327, 0.31063, 0.27195, -0.01044, -0.00636}, {"(1,2), Fermi constant", 0.00071, -0.02315, 0.31067, 0.27196, -0.01039, -0.00637},
         {"(1,2), α(0)", -0.05816, 0.03743, 0.31080, 0.27209, -0.01020, -0.00623}],
    sanc:table("Table 1 from its own columns", ["", "R from the two corrections", "paper", "Δ sin²θ from R", "paper", "Δ⁻ sin²θ from R⁻", "paper"],
        [[N, f(0.31764 * (1 + A) / (1 - B), 5), f(R, 5), f((R - 0.31764) / (1 - 40 / 27 * 0.22216), 5), f(D, 5), f(Rm - 0.27831, 5), f(Dm, 5)] || {N, A, B, R, Rm, D, Dm} <- T]).

charge(Q) -> case round(3 * Q) of 0 -> "0"; 2 -> "2/3"; -1 -> "−1/3" end.
