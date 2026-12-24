%% pq_radical: exact arithmetic over a tower of radicals, and the M3 certificate built on it (decision record Q4).
-module(pq_radical_tests).
-include_lib("eunit/include/eunit.hrl").

%% a two-variable tower to test the reduction: s = 2^(1/4), and t with t^2 = (3/2) s^2 - 2
tower2() ->
    S = pq_radical:var(1, 2),
    [{4, pq_radical:const(2, 2)}, {2, pq_radical:sub(pq_radical:scale(pq_radical:mul(S, S), {3, 2}), pq_radical:const(2, 2))}].

%% KLM's NS gate needs only s = 2^(1/4): its nested radical sqrt(3/sqrt 2 - 2) denests to 2^(1/4) - 2^(-1/4)
tower() -> [{4, c(2)}].

c(Q) -> pq_radical:const(Q, 1).
s(K) -> pq_radical:product(lists:duplicate(K, pq_radical:var(1, 1)), 1).

%% the reduction is exact: the cofactors times the relations plus the remainder give back the polynomial
reduce_test() ->
    Tower = tower2(),
    S = fun(K) -> pq_radical:product(lists:duplicate(K, pq_radical:var(1, 2)), 2) end,
    T = pq_radical:var(2, 2),
    P = pq_radical:sum([S(9), pq_radical:mul(S(3), pq_radical:mul(T, T)), pq_radical:scale(T, {5, 7})], 2),
    {Rem, Cs} = pq_radical:reduce(P, Tower),
    Rel = [pq_radical:sub(S(4), element(2, lists:nth(1, Tower))),
           pq_radical:sub(pq_radical:mul(T, T), element(2, lists:nth(2, Tower)))],
    Back = pq_radical:sum([Rem | [pq_radical:mul(C, R) || {C, R} <- lists:zip(Cs, Rel)]], 2),
    ?assertEqual(P, Back),
    % and the remainder is in normal form: below s^4 and t^2
    ?assert(lists:all(fun({A, B}) -> A < 4 andalso B < 2 end, maps:keys(Rem))).

%% sqrt 2 squared is 2, and 2^(-1/4) times 2^(1/4) is 1
radicals_test() ->
    ?assertEqual(c(2), pq_radical:normal(pq_radical:mul(s(2), s(2)), tower())),
    ?assertEqual(c(1), pq_radical:normal(pq_radical:mul(s(1), pq_radical:scale(s(3), {1, 2})), tower())).

%% KLM's NS gate (Nature 409, 46, Eq. 9): the matrix is orthogonal, and the heralded amplitudes for 0, 1 and 2
%% photons are 1/2, 1/2 and -1/2, so it succeeds with probability exactly 1/4
klm_ns_test() ->
    U = klm(),
    Tower = tower(),
    [?assertEqual(case I of J -> c(1); _ -> c(0) end,
                  pq_radical:normal(pq_radical:sum([pq_radical:mul(lists:nth(K, lists:nth(I, U)),
                                                                   lists:nth(K, lists:nth(J, U))) || K <- [1, 2, 3]], 1),
                                    Tower))
     || I <- [1, 2, 3], J <- [1, 2, 3]],
    [U00, U01, _] = lists:nth(1, U),
    [U10, U11, _] = lists:nth(2, U),
    ?assertEqual(c({1, 2}), pq_radical:permanent([[U11]], Tower)),
    ?assertEqual(c({1, 2}), pq_radical:permanent([[U00, U01], [U10, U11]], Tower)),
    % two photons: the permanent of the 3 x 3 matrix with mode 0 twice, over 2!
    ?assertEqual(c(-1), pq_radical:permanent([[U00, U00, U01], [U00, U00, U01], [U10, U10, U11]], Tower)).

klm() ->
    Half = c({1, 2}),
    Q = pq_radical:scale(s(3), {1, 2}),                                % 2^(-1/4) = s^3/2
    M = pq_radical:sub(Half, pq_radical:scale(s(2), {1, 2})),          % 1/2 - 1/sqrt 2
    T = pq_radical:sub(s(1), Q),                                       % sqrt(3/sqrt 2 - 2) = 2^(1/4) - 2^(-1/4)
    [[pq_radical:sub(c(1), s(2)), Q, T],
     [Q, Half, M],
     [T, M, pq_radical:sub(s(2), Half)]].

%% the denesting: (2^(1/4) - 2^(-1/4))^2 = 3/sqrt 2 - 2, the radicand KLM print; and it is the positive root,
%% 0.3483 > 0 (s (1 - s^2/2) with s^2 = sqrt 2 < 2)
denesting_test() ->
    T = pq_radical:sub(s(1), pq_radical:scale(s(3), {1, 2})),
    ?assertEqual(pq_radical:sub(pq_radical:scale(s(2), {3, 2}), c(2)), pq_radical:normal(pq_radical:mul(T, T), tower())),
    ?assert(math:pow(2, 0.25) - math:pow(2, -0.25) > 0).

%% the certificate: a theorem over ℝ with the relations as hypotheses, proved by linear_combination; a wrong claim
%% is refused before any Lean is written
certificate_test() ->
    [U00, U01, _] = lists:nth(1, klm()),
    [U10, U11, _] = lists:nth(2, klm()),
    Perm = pq_radical:add(pq_radical:mul(U00, U11), pq_radical:mul(U01, U10)),
    {ok, #{source := S}} = pq_lean:radical_identity(Perm, c({1, 2}), tower(), [s], #{checker => none}),
    ?assertMatch({_, _}, binary:match(S, <<"theorem pqcf_radical_identity (s : ℝ) (h1 : s ^ 4 = "/utf8>>)),
    ?assertMatch({_, _}, binary:match(S, <<"linear_combination">>)),
    ?assertMatch({error, {pq_lean, {not_an_identity, _}}},
                 pq_lean:radical_identity(Perm, c({1, 3}), tower(), [s], #{checker => none})).
