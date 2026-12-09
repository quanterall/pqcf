%% pq_modular (plan "brane theory and M-theory", BR4): modular forms and lattice theta series, exactly, against the
%% classical values (J.-P. Serre, A Course in Arithmetic, chapter VII; J. H. Conway, N. J. A. Sloane, Sphere Packings,
%% Lattices and Groups, chapters 4 and 16; OEIS A000594 for tau, A000521 for j).
-module(pq_modular_tests).
-include_lib("eunit/include/eunit.hrl").

ramanujan_test() ->
    ?assertEqual([1, -24, 252, -1472, 4830, -6048, -16744, 84480, -113643, -115920], [pq_modular:tau(N) || N <- lists:seq(1, 10)]),
    N = 12,
    E4 = pq_modular:eisenstein(4, N), E6 = pq_modular:eisenstein(6, N),
    % Delta = q prod (1 - q^n)^24 = (E4^3 - E6^2) / 1728
    ?assertEqual(pq_modular:delta(N), pq_modular:scale(pq_modular:sub(pq_modular:pow(E4, 3, N), pq_modular:pow(E6, 2, N)), {1, 1728})),
    % the space of weight-8 forms is one-dimensional: E4^2 = E8; weight 10: E4 E6 = E10
    ?assertEqual(pq_modular:eisenstein(8, N), pq_modular:mul(E4, E4, N)),
    ?assertEqual(pq_modular:eisenstein(10, N), pq_modular:mul(E4, E6, N)).

j_test() ->
    ?assertEqual({-1, [1, 744, 196884, 21493760, 864299970, 20245856256, 333202640600]}, pq_modular:j(6)).

%% the E8 lattice (the root lattice of E8, Gram matrix its Cartan matrix) is even and self-dual: its theta series is
%% the weight-4 form E4 = 1 + 240 sum sigma_3(n) q^n
e8_lattice_test() ->
    ?assertEqual(pq_modular:eisenstein(4, 6), pq_modular:lattice_theta(pq_liealg:cartan(e, 8), 6)).

%% the heterotic strings' lattices: E8 + E8 and D16+ (Spin(32)/Z2) are different lattices with the same theta series
%% E4^2 = E8 (J. Milnor's example of isospectral tori; D. J. Gross, J. A. Harvey, E. Martinec, R. Rohm, Nucl. Phys. B
%% 256 (1985) 253); the D16 root lattice alone, not self-dual, lacks the spinor class's 2^15 vectors of norm 4
heterotic_lattices_test_() ->
    {timeout, 300, fun() ->
        N = 8,
        E4 = pq_modular:eisenstein(4, N),
        D16p = pq_modular:d16_plus_theta(N),
        ?assertEqual(pq_modular:mul(E4, E4, N), D16p),
        E8 = pq_liealg:cartan(e, 8),
        Z8 = lists:duplicate(8, 0),
        E8E8 = [R ++ Z8 || R <- E8] ++ [Z8 ++ R || R <- E8],
        ?assertEqual(lists:sublist(D16p, 3), pq_modular:lattice_theta(E8E8, 3)),
        [1, 480, D16root4] = pq_modular:lattice_theta(pq_liealg:cartan(d, 16), 3),
        ?assertEqual(lists:nth(3, D16p) - D16root4, 1 bsl 15)
    end}.

bernoulli_test() ->
    ?assertEqual([{1, 1}, {-1, 2}, {1, 6}, {0, 1}, {-1, 30}, {0, 1}, {1, 42}, {0, 1}, {-1, 30}, {0, 1}, {5, 66}, {0, 1}, {-691, 2730}],
                 [pq_modular:bernoulli(K) || K <- lists:seq(0, 12)]).
