%% evolution of parton densities (pq_dglap)
-module(pq_dglap_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps, {A, B}).

%% the coupling: values of https://arxiv.org/abs/hep-ph/0204316 with 0.35 at 2 GeV^2, there and back, and the derivative
strong_test() ->
    M0 = math:sqrt(2), V = {variable, M0, 4.5}, A = fun(O, N) -> 2 * math:pi() * (pq_dglap:strong({0.35, M0}, O, N))(1.0e4) end,
    near(A(2, 4), 0.110902, 6.0e-7), near(A(2, V), 0.116032, 6.0e-7), near(A(1, V), 0.122306, 6.0e-7),
    near(2 * math:pi() * (pq_dglap:strong({A(2, V), 100.0}, 2, {variable, 1.0, 4.5}))(2.0), 0.3500, 3.0e-2),
    Up = pq_dglap:strong({0.118, 91.0}, 2, {variable, 1.4, 4.5}), Back = pq_dglap:strong({2 * math:pi() * Up(4.0), 2.0}, 2, {variable, 1.4, 4.5}), near(2 * math:pi() * Back(8281.0), 0.118, 1.0e-12),
    F = pq_dglap:strong({0.3, 3.0}, 2, 4), X = F(9.0), near((F(9.0 * 1.0001) - F(9.0 / 1.0001)) / 2 / math:log(1.0001), -X * X * (25 / 6 + 77 / 6 * X), 1.0e-9).

%% five digits of the benchmark tables at 10^4 GeV^2, second order: x u_v, 2 x (ubar + dbar), x (c + cbar), x (b + bbar), x g
benchmark_test_() ->
    {timeout, 60, fun() ->
        M0 = math:sqrt(2), X = pq_dglap:grid(1.0e-5, 1.0e-3, 200),
        [begin
             R = pq_dglap:evolve(pq_dglap:benchmark(X), #{from => M0, to => 100.0, strong => pq_dglap:strong({0.35, M0}, 2, Nf), electromagnetic => fun(_) -> 0.0 end, flavours => Nf}),
             G = fun(Q, Y) -> pq_dglap:at(Y, X, maps:get(Q, R, [0.0 || _ <- X])) end,
             [[near(P / W, 1.0, 1.5e-4) || {P, W} <- lists:zip([G(2, Y) - G(-2, Y), 2 * (G(-1, Y) + G(-2, Y)), 2 * G(4, Y)] ++ [2 * G(5, Y) || Nf =/= 4] ++ [G(gluon, Y)], V)] || {Y, V} <- T]
         end || {Nf, T} <- [{4, [{1.0e-3, [5.7926e-2, 6.1648, 2.3878, 31.502]}, {0.1, [0.55452, 0.39336, 6.0351e-2, 0.89867]}, {0.7, [2.0429e-2, 5.3622e-5, 2.7807e-6, 3.8721e-4]}]},
                            {{variable, M0, 4.5}, [{1.0e-3, [5.8507e-2, 6.1772, 2.3949, 1.7801, 30.245]}, {0.1, [0.55324, 0.39099, 6.0071e-2, 3.5441e-2, 0.85586]}]}]]
    end}.

%% with photons: quark number and momentum are conserved, for any colour factor; leptons take momentum
momentum_test_() ->
    {timeout, 60, fun() ->
        X = pq_dglap:grid(1.0e-9, 1.0e-3, 240), U = [math:log(Y / (1 - Y)) || Y <- X], H = (lists:last(U) - hd(U)) / 239, D = pq_dglap:toy(X),
        Sum = fun(F, P) -> H * lists:sum([V * math:pow(Y, P) * (1 - Y) || {Y, V} <- lists:zip(X, F)]) end, All = fun(R) -> lists:sum([Sum(maps:get(K, R), 1) || K <- maps:keys(R) -- [x]]) end,
        Val = fun(R, Q) -> Sum(lists:zipwith(fun(A, B) -> A - B end, maps:get(Q, R), maps:get(-Q, R)), 0) end,
        [begin R = pq_dglap:evolve(D, maps:merge(pq_dglap:toy_couplings(), #{from => 2.0, to => 100.0, colour => C, leptons => L})), near(All(R) / All(D), 1.0, case L of 0 -> 1.0e-4; _ -> 5.0e-4 end),
               case L of 0 -> ok; _ -> ?assert(All(R) < All(D)) end, [near(Val(R, Q) / Val(D, Q), 1.0, 3.0e-4) || Q <- [1, 2]] end || {C, L} <- [{1, 0}, {3, 0}, {3, 3}]]
    end}.

%% a photon alone only splits: x gamma falls as in quantum electrodynamics with the colour factor
photon_test() ->
    X = pq_dglap:grid(1.0e-3, 1.0e-2, 40), G = [Y * (1 - Y) || Y <- X], A = 0.01, F = fun(C, L) -> maps:get(photon, pq_dglap:evolve(#{x => X, photon => G}, #{from => 1.0, to => 10.0, strong => fun(_) -> 0.0 end, electromagnetic => fun(_) -> A end, colour => C, leptons => L})) end,
    T = math:log(100.0), Loss = fun(C, L) -> hd(lists:reverse(F(C, L))) / lists:last(G) end,
    near(Loss(3, 3), math:exp(-A * T * 2 / 3 * (3 * 10 / 9 + 3)), 2.0e-3), near(Loss(3, 0) / Loss(1, 0), math:exp(-A * T * 2 / 3 * 20 / 9), 1.0e-3).
