%% pq_lean: the Lean statements PQCF writes for its results (no Lean needed; lean-check's own tests and the
%% integration run inside the lean-check image check them with Lean).
-module(pq_lean_tests).
-include_lib("eunit/include/eunit.hrl").

src(R) -> {ok, #{source := S}} = R, S.

to_lean_test() ->
    ?assertEqual(<<"((x ^ 2) + (-1))">>, unicode:characters_to_binary(pq_lean:to_lean({add, [{pow, {sym, x}, 2}, -1]}))),
    ?assertEqual(<<"(((3 : ℚ) / 4) * «end»)"/utf8>>, unicode:characters_to_binary(pq_lean:to_lean({mul, [{rat, 3, 4}, {sym, 'end'}]}))),
    ?assertError({pq_lean, {not_a_polynomial, _}}, pq_lean:to_lean({pow, {sym, x}, -1})).

factor_test() ->
    {ok, E} = pq_symbolic:parse(<<"x^2 - y^2">>),
    % integer coefficients: a reflective certificate (PqcfCert, decided by the kernel)
    S = src(pq_lean:factor(E, #{checker => none})),
    ?assertMatch({_, _}, binary:match(S, <<"-- variables: v 0 = x, v 1 = y">>)),
    ?assertMatch({_, _}, binary:match(S, <<"theorem pqcf_factor : ∀ ρ : ℕ → ℚ,"/utf8>>)),
    ?assertMatch({_, _}, binary:match(S, <<"PqcfCert.cert _ _ (by decide +kernel)">>)),
    % on request, the statement over ℚ with ring
    T = src(pq_lean:factor(E, #{checker => none, method => tactic})),
    ?assertMatch({_, _}, binary:match(T, <<"theorem pqcf_factor (x y : ℚ) :"/utf8>>)),
    ?assertMatch({_, _}, binary:match(T, <<":= by\n  ring">>)).

%% the E terms: balanced trees of sums and products
cert_term_test() ->
    I = #{x => 0, y => 1},
    ?assertEqual(<<".add (.add (.v 0) (.c 2)) (.add (.mul (.c (-3)) (.v 1)) (.pow (.v 0) 4))">>,
                 iolist_to_binary(pq_lean:cert_term({add, [{sym, x}, 2, {mul, [-3, {sym, y}]}, {pow, {sym, x}, 4}]}, I))).

gcd_test() ->
    {ok, A} = pq_symbolic:parse(<<"x^2 - 1">>),
    {ok, B} = pq_symbolic:parse(<<"x^2 + 2*x + 1">>),
    S = src(pq_lean:gcd(A, B, #{checker => none})),
    ?assertMatch({_, _}, binary:match(S, <<"theorem pqcf_gcd : ∀ ρ : ℕ → ℚ,"/utf8>>)),
    % two identities, two certificates
    ?assertMatch({_, _}, binary:match(S, <<"⟨PqcfCert.cert _ _ (by decide +kernel) ρ, PqcfCert.cert _ _ (by decide +kernel) ρ⟩"/utf8>>)).

linear_test() ->
    % 2 x + y = 3, x - y = 0: x = y = 1
    S = src(pq_lean:linear([{[2, 1], 3}, {[1, -1], 0}], [1, 1], #{checker => none})),
    ?assertEqual(<<"set_option maxHeartbeats 0 in\nset_option maxRecDepth 512 in\ntheorem pqcf_linear :\n    (((2 * 1) + (1 * 1)) : ℚ) = 3 ∧ (((1 * 1) + ((-1) * 1)) : ℚ) = 0 := by\n  norm_num\n"/utf8>>, S).

%% the detector statistics of an error model (pq_qec, decision record Q1)
detector_rate_test() ->
    S = src(pq_lean:detector_rate([{1, 100}, {1, 50}], #{checker => none})),
    ?assertEqual(<<"set_option maxHeartbeats 0 in\nset_option maxRecDepth 512 in\n"
                   "theorem pqcf_detector_rate :\n    "
                   "((((1 : \x{211a}) / 2) * (1 + ((-1) * ((1 + ((-2) * ((1 : \x{211a}) / 100))) * "
                   "(1 + ((-2) * ((1 : \x{211a}) / 50))))))) : \x{211a}) = ((37 : \x{211a}) / 1250) := by\n  norm_num\n"/utf8>>, S),
    % the value is pq_qec's, so a wrong statement cannot be written by hand here: both come from the same model
    {ok, M} = pq_qec:from_dem(<<"error(0.01) D0\nerror(0.02) D0\n">>),
    ?assertEqual({37, 1250}, maps:get(0, pq_qec:detector_rates(M))).

detector_total_test() ->
    S = src(pq_lean:detector_total([{1, 100}, {37, 1250}], #{checker => none})),
    ?assertMatch({_, _}, binary:match(S, <<"theorem pqcf_detector_total :"/utf8>>)),
    ?assertMatch({_, _}, binary:match(S, <<"= ((99 : \x{211a}) / 2500) := by\n  norm_num"/utf8>>)),
    % integers stay integers
    T = src(pq_lean:detector_total([{1, 2}, {1, 2}], #{checker => none})),
    ?assertMatch({_, _}, binary:match(T, <<"= 1 := by"/utf8>>)).

%% a plain identity: integer coefficients take the reflective path, a name and a tactic can be asked for
identity_test() ->
    S = src(pq_lean:identity({add, [{pow, {sym, x}, 2}, 1]}, {add, [1, {pow, {sym, x}, 2}]}, #{checker => none})),
    ?assertMatch({_, _}, binary:match(S, <<"theorem pqcf_identity : ∀ ρ : ℕ → ℚ,"/utf8>>)),
    T = src(pq_lean:identity({mul, [{rat, 1, 2}, 2]}, 1, #{checker => none})),
    ?assertMatch({_, _}, binary:match(T, <<":= by\n  norm_num">>)),
    U = src(pq_lean:identity({sym, x}, {sym, x}, #{checker => none, name => <<"pqcf_trivial">>,
                                                   method => tactic})),
    ?assertMatch({_, _}, binary:match(U, <<"theorem pqcf_trivial (x : ℚ)"/utf8>>)),
    ?assertMatch({_, _}, binary:match(U, <<":= by\n  ring">>)).

%% the repetition code: the enumeration over the 2^d patterns against the binomial closed form, for every p
repetition_failure_test() ->
    S = src(pq_lean:repetition_failure(3, #{checker => none})),
    ?assertMatch({_, _}, binary:match(S, <<"-- variables: v 0 = p">>)),
    ?assertMatch({_, _}, binary:match(S, <<"theorem pqcf_repetition_failure : ∀ ρ : ℕ → ℚ,"/utf8>>)),
    ?assertMatch({_, _}, binary:match(S, <<"PqcfCert.cert _ _ (by decide +kernel)">>)),
    % the statement grows with the enumeration, not with the closed form
    ?assert(byte_size(src(pq_lean:repetition_failure(9, #{checker => none}))) > 10 * byte_size(S)).

%% the p-value of a two-sided binomial test at P = 1/2, as the sum of exact point probabilities
binomial_test_test() ->
    S = src(pq_lean:binomial_test(3, 10, #{checker => none})),
    ?assertEqual(<<"set_option maxHeartbeats 0 in\nset_option maxRecDepth 512 in\n"
                   "theorem pqcf_binomial_test :\n    "
                   "((2 * (((1 : \x{211a}) / 1024) + ((5 : \x{211a}) / 512) + ((45 : \x{211a}) / 1024) + "
                   "((15 : \x{211a}) / 128))) : \x{211a}) = ((11 : \x{211a}) / 32) := by\n  norm_num\n"/utf8>>, S),
    % PQCF's p-value is that value capped at 1
    ?assertEqual({11, 32}, pq_mc:binomial_test_half(3, 10)),
    ?assertEqual({1, 1}, pq_mc:binomial_test_half(5, 10)).

%% qubit circuits: the run gate by gate, and an outcome probability (decision record Q3)
qubit_run_test() ->
    S = src(pq_lean:qubit_run(2, [{h, 0}, {cnot, 0, 1}], #{checker => none})),
    ?assertMatch({_, _}, binary:match(S, <<"theorem pqcf_qubit_run (j s : ℚ)"/utf8>>)),
    % the relations of the ring appear as cofactors, and the conjunction is split before ring
    ?assertMatch({_, _}, binary:match(S, <<"((s ^ 2) + (-2))">>)),
    ?assertMatch({_, _}, binary:match(S, <<"((j ^ 2) + 1)">>)),
    ?assertMatch({_, _}, binary:match(S, <<"⟩ <;> ring"/utf8>>)),
    % one identity per basis state and gate
    ?assertEqual(8, length(binary:matches(S, <<"((s ^ 2) + (-2))">>))).

qubit_probability_test() ->
    % P(00) of a Bell pair is 1/2, which follows from the amplitudes only because s^2 = 2
    S = src(pq_lean:qubit_probability(2, [{h, 0}, {cnot, 0, 1}], #{0 => 0, 1 => 0}, #{checker => none})),
    ?assertEqual(<<"set_option maxHeartbeats 0 in\nset_option maxRecDepth 512 in\n"
                   "theorem pqcf_qubit_probability (j s : \x{211a}) :\n    "
                   "(((((1 : \x{211a}) / 4) * (s ^ 2) * 1)) : \x{211a}) = (((((1 : \x{211a}) / 2) * 1 * 1)) + "
                   "(((((1 : \x{211a}) / 4) * 1 * 1)) * ((s ^ 2) + (-2))) + (0 * ((j ^ 2) + 1))) := by\n  ring\n"/utf8>>, S),
    % Grover marking |101>, two iterations: 121/128, and the certificate is one identity whatever the circuit's size
    Hs = [{h, 0}, {h, 1}, {h, 2}],
    Ccz = [{h, 2}, {ccx, 0, 1, 2}, {h, 2}],
    Oracle = [{x, 1}] ++ Ccz ++ [{x, 1}],
    Diff = Hs ++ [{x, 0}, {x, 1}, {x, 2}] ++ Ccz ++ [{x, 0}, {x, 1}, {x, 2}] ++ Hs,
    G = Hs ++ Oracle ++ Diff ++ Oracle ++ Diff,
    P = src(pq_lean:qubit_probability(3, G, #{0 => 1, 1 => 0, 2 => 1}, #{checker => none})),
    ?assertMatch({_, _}, binary:match(P, <<"((121 : ℚ) / 128)"/utf8>>)).
