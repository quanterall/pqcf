%% pq_nu_dis: the formulas of https://arxiv.org/abs/hep-ph/0407203 against each other, against convolutions, and against diagrams and photons
-module(pq_nu_dis_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps, {A, B}).
rust() -> try pq_nif:nif_version() of _ -> true catch error:_ -> false end.

sums_test() ->
    B = #{s => 30.0, z => 8315.0, quark => 0.0049, lepton => 0.01, m2 => 0.0025, la => 1.0e-18, wm => 1.0e-5, gl => -0.35, gr => 0.15},
    [begin P = B#{q => Q, y => Y}, {V, S, H} = pq_nu_dis:parts(Pr, P), near(V + S + H, pq_nu_dis:closed(Pr, P, none), 1.0e-11) end
     || Pr <- [{cc, nu}, {cc, antinu}, {nc, nu}, {nc, antinu}], Q <- [-2 / 3, 0, 1 / 3, 2 / 3], Y <- [0.05, 0.4, 0.95]],
    near(pq_nu_dis:misprint(2 / 3), math:pi() * math:pi() / 3, 1.0e-14).

logarithms_test() ->
    [near(pq_nu_dis:radiator(N, Nu, Y), pq_nu_dis:leading(N, Nu, Y), 1.0e-9) || N <- [1, 2], Nu <- [nu, antinu], Y <- [0.1, 0.5, 0.8]],
    near(pq_nu_dis:leading(2, antinu, 0.5) - pq_nu_dis:leading(2, {printed, antinu}, 0.5), -2 * math:log(2) * math:log(2), 1.0e-12),
    % the sum's logarithm of the lepton's mass is the first order one
    P = #{s => 30.0, z => 8315.0, quark => 0.0049, q => 2 / 3, y => 0.3},
    [near(pq_nu_dis:closed({cc, Nu}, P#{lepton => 0.01}, msbar) - pq_nu_dis:closed({cc, Nu}, P#{lepton => 0.01 * math:exp(1)}, msbar), pq_nu_dis:leading(1, Nu, 0.3) / 2, 1.0e-11) || Nu <- [nu, antinu]].

%% independent of the cut, the photon's mass and, for the final state, of nothing else than the paper's logarithms
diagrams_test_() ->
    {timeout, 120, fun() ->
        [begin
             #{total := T, par := P, pole := Pole} = pq_nu_dis:diagrams({cc, Nu}, #{y => 0.3, q => Q}, O#{points => 200000}), near(Pole, 0.0, 1.0e-6), near(T, pq_nu_dis:closed({cc, Nu}, P, none), 0.03)
         end || rust(), {Nu, Q, O} <- [{nu, -1 / 3, #{}}, {antinu, 2 / 3, #{}}, {antinu, 2 / 3, #{cut => 1.0e-3, la => {1, 100000000000000000}}}, {nu, 0, #{mass => {1, 200000000}}}]]
    end}.

neutral_photons_test_() ->
    {timeout, 60, fun() ->
        [begin
             #{total := T, par := P, pole := Pole} = pq_nu_dis:diagrams({nc, Nu}, #{y => 0.5, q => 2 / 3}, #{points => 200000}), near(Pole, 0.0, 1.0e-9), near(T, pq_nu_dis:closed({nc, nu}, P#{gl => Gl, gr => Gr}, none), 0.01)
         end || rust(), {Nu, Gl, Gr} <- [{nu, 1, 0}, {antinu, 0, 1}]]
    end}.

%% rho and kappa from diagrams, in units of alpha / (4 pi sw^2) = 0.0026
couplings_test_() ->
    {timeout, 60, fun() ->
        O = pq_nu_dis:input(#{}),
        [begin
             {R, K, {P1, P2}} = pq_nu_dis:neutral(5.0, F, O), {Rp, Kp} = pq_nu_dis:neutral_closed(5.0, F, O), near(P1, 0.0, 1.0e-8), near(P2, 0.0, 1.0e-8), near(R, Rp, 0.06), near(K, Kp, 0.04)
         end || rust(), F <- [{2 / 3, 0.5}, {-1 / 3, -0.5}]]
    end}.

%% points of the paper's figures
figures_test() ->
    #{mw := W, mz := Z, sw2 := S2} = pq_nu_dis:input(#{}), Al = math:sqrt(2) * 1.16639e-5 * W * W * S2 / math:pi(), S = 2 * 0.938272 * 80 * 0.5, P = #{s => S, z => Z * Z, quark => 0.0044, lepton => 0.0111637},
    near(pq_nu_dis:percent({cc, nu}, P#{y => 0.983, q => -1 / 3}, #{alpha => Al}), 4.525, 0.02),
    near(pq_nu_dis:percent({nc, nu}, P#{y => 0.4717, q => 2 / 3}, #{alpha => Al, i3 => 0.5, q2 => S * 0.4717}), -2.570, 0.04).
