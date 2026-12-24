%% pq_qubit: exact qubit circuits (decision record Q3). The state vector is checked against a dense reference built
%% from the textbook gate matrices, written out here independently of the module's own definitions.
-module(pq_qubit_tests).
-include_lib("eunit/include/eunit.hrl").

-define(R0, {0, 1}).
-define(R1, {1, 1}).

%%% The ring Q(i)[sqrt 2]

ring_test() ->
    I = pq_qubit:one(),
    Z = pq_qubit:zero(),
    ?assert(pq_qubit:is_zero(Z)),
    ?assertEqual(I, pq_qubit:mul(I, I)),
    ?assertEqual(Z, pq_qubit:mul(I, Z)),
    % |(1 + i)/sqrt 2| = 1: the T phase is a unit
    T = {{q, ?R0, ?R0}, {q, {1, 2}, {1, 2}}},
    ?assertEqual({?R1, ?R0}, pq_qubit:norm_sq(T)),
    % (sqrt 2)^2 = 2
    S = {{q, ?R0, ?R0}, {q, ?R1, ?R0}},
    ?assertEqual({{q, {2, 1}, ?R0}, {q, ?R0, ?R0}}, pq_qubit:mul(S, S)),
    % i^2 = -1
    Im = {{q, ?R0, ?R1}, {q, ?R0, ?R0}},
    ?assertEqual({{q, {-1, 1}, ?R0}, {q, ?R0, ?R0}}, pq_qubit:mul(Im, Im)).

%%% Known states

bell_test() ->
    S = pq_qubit:run(pq_qubit:state(2), [{h, 0}, {cnot, 0, 1}]),
    ?assertEqual({{1, 2}, ?R0}, pq_qubit:probability(S, #{0 => 0, 1 => 0})),
    ?assertEqual({{1, 2}, ?R0}, pq_qubit:probability(S, #{0 => 1, 1 => 1})),
    ?assertEqual({?R0, ?R0}, pq_qubit:probability(S, #{0 => 0, 1 => 1})),
    ?assertEqual({?R0, ?R0}, pq_qubit:probability(S, #{0 => 1, 1 => 0})).

ghz_test() ->
    S = pq_qubit:run(pq_qubit:state(3), [{h, 0}, {cnot, 0, 1}, {cnot, 1, 2}]),
    ?assertEqual({{1, 2}, ?R0}, pq_qubit:probability(S, #{0 => 0, 1 => 0, 2 => 0})),
    ?assertEqual({{1, 2}, ?R0}, pq_qubit:probability(S, #{0 => 1, 1 => 1, 2 => 1})),
    ?assertEqual({?R1, ?R0}, total(S, 3)).

%% H T H on one qubit: cos^2(pi/8) = (2 + sqrt 2)/4, which is where a rounded gate set would stop being exact
t_phase_test() ->
    S = pq_qubit:run(pq_qubit:state(1), [{h, 0}, {t, 0}, {h, 0}]),
    ?assertEqual({{1, 2}, {1, 4}}, pq_qubit:probability(S, #{0 => 0})),
    ?assertEqual({{1, 2}, {-1, 4}}, pq_qubit:probability(S, #{0 => 1})),
    ?assertEqual({?R1, ?R0}, total(S, 1)),
    ?assertEqual({error, irrational}, pq_qubit:rational(pq_qubit:probability(S, #{0 => 0}))).

%% S = T^2 and Z = S^2, as gates on a superposition
phase_powers_test() ->
    Of = fun(Gs) -> pq_qubit:amplitudes(pq_qubit:run(pq_qubit:state(1), [{h, 0} | Gs])) end,
    ?assertEqual(Of([{s, 0}]), Of([{t, 0}, {t, 0}])),
    ?assertEqual(Of([{z, 0}]), Of([{s, 0}, {s, 0}])),
    ?assertEqual(Of([{phase, 0, 2}]), Of([{s, 0}])),
    ?assertEqual(Of([{phase, 0, 3}]), Of([{t, 0}])),
    ?assertEqual(Of([{phase, 0, 1}]), Of([{z, 0}])).

%% teleportation: the four outcomes of the two measured qubits are equally likely, and the corrections are right
teleportation_test() ->
    % qubit 0 carries the state to send (T H |0>), qubits 1 and 2 share a Bell pair
    Prepare = [{h, 0}, {t, 0}, {h, 1}, {cnot, 1, 2}, {cnot, 0, 1}, {h, 0}],
    S = pq_qubit:run(pq_qubit:state(3), Prepare),
    [?assertEqual({{1, 4}, ?R0}, pq_qubit:probability(S, #{0 => A, 1 => B}))
     || A <- [0, 1], B <- [0, 1]],
    ?assertEqual({?R1, ?R0}, total(S, 3)).

%% Grover on three qubits, marking |101>: the textbook sin^2((2k + 1) theta) with sin theta = 1/sqrt 8, which is
%% 25/32 after one iteration and 121/128 after two
grover_test() ->
    All = [0, 1, 2],
    Hs = [{h, Q} || Q <- All],
    Ccz = fun(T) -> [{h, T}, {ccx, 0, 1, 2}, {h, T}] end,
    Oracle = [{x, 1}] ++ Ccz(2) ++ [{x, 1}],                % the phase of |101> alone
    Diffusion = Hs ++ [{x, Q} || Q <- All] ++ Ccz(2) ++ [{x, Q} || Q <- All] ++ Hs,
    Marked = #{0 => 1, 1 => 0, 2 => 1},
    One = pq_qubit:run(pq_qubit:state(3), Hs ++ Oracle ++ Diffusion),
    ?assertEqual({{25, 32}, ?R0}, pq_qubit:probability(One, Marked)),
    ?assertEqual({?R1, ?R0}, total(One, 3)),
    Two = pq_qubit:run(One, Oracle ++ Diffusion),
    ?assertEqual({{121, 128}, ?R0}, pq_qubit:probability(Two, Marked)),
    ?assertEqual({?R1, ?R0}, total(Two, 3)),
    % the probability is rational here, unlike the T-phase case
    ?assertEqual({121, 128}, pq_qubit:rational(pq_qubit:probability(Two, Marked))).

%%% The dense reference: the full 2^n matrices, from the textbook entries

dense_test() ->
    Circuits = [{1, [{h, 0}, {t, 0}, {h, 0}, {s, 0}]},
                {2, [{h, 0}, {cnot, 0, 1}, {z, 1}, {h, 1}, {swap, 0, 1}]},
                {3, [{h, 0}, {h, 1}, {h, 2}, {ccx, 0, 1, 2}, {t, 2}, {cz, 0, 2}, {y, 1}, {h, 0}]},
                {3, [{x, 2}, {control, 2, {h, 0}}, {cnot, 0, 1}, {s, 1}, {swap, 1, 2}, {t, 0}]},
                {4, [{h, 0}, {h, 3}, {cnot, 0, 1}, {ccx, 1, 2, 3}, {cz, 0, 3}, {t, 1}, {y, 2}, {h, 1}, {swap, 0, 2}]}],
    [begin
         Got = pq_qubit:amplitudes(pq_qubit:run(pq_qubit:state(N), Gates)),
         Want = dense(N, Gates),
         ?assertEqual(normalise(Want), normalise(Got))
     end || {N, Gates} <- Circuits].

%% the state as a map, zeros dropped, for comparison
normalise(Amps) -> maps:filter(fun(_, A) -> not pq_qubit:is_zero(A) end, Amps).

%% the reference: start from |0..0> and multiply by each gate's matrix, entry by entry
dense(N, Gates) ->
    V0 = maps:from_list([{I, case I of 0 -> pq_qubit:one(); _ -> pq_qubit:zero() end} || I <- indices(N)]),
    lists:foldl(fun(G, V) -> step(N, G, V) end, V0, Gates).

indices(N) -> lists:seq(0, (1 bsl N) - 1).

step(N, G, V) ->
    maps:from_list([{J, lists:foldl(fun(I, Acc) ->
                                            pq_qubit:add(Acc, pq_qubit:mul(entry(N, G, J, I), maps:get(I, V)))
                                    end, pq_qubit:zero(), indices(N))} || J <- indices(N)]).

%% <J| G |I> for each gate of the set, written from the textbook matrices
entry(N, {control, C, G}, J, I) ->
    case {bit(I, N, C), bit(J, N, C)} of
        {1, 1} -> entry(N, G, J, I);
        {0, 0} -> delta(I, J);
        _ -> pq_qubit:zero()
    end;
entry(N, {cnot, C, T}, J, I) -> entry(N, {control, C, {x, T}}, J, I);
entry(N, {cz, C, T}, J, I) -> entry(N, {control, C, {z, T}}, J, I);
entry(N, {ccx, A, B, T}, J, I) -> entry(N, {control, A, {control, B, {x, T}}}, J, I);
entry(N, {swap, A, B}, J, I) ->
    case swapped(I, N, A, B) =:= J of true -> pq_qubit:one(); false -> pq_qubit:zero() end;
entry(N, {Kind, Q}, J, I) -> one_qubit(N, Kind, Q, J, I);
entry(N, {phase, Q, K}, J, I) -> one_qubit(N, {phase, K}, Q, J, I).

one_qubit(N, Kind, Q, J, I) ->
    case I bxor J of
        0 -> matrix(Kind, bit(I, N, Q), bit(I, N, Q));                 % the diagonal entry
        D when D =:= (1 bsl (N - 1 - Q)) -> matrix(Kind, bit(J, N, Q), bit(I, N, Q));
        _ -> pq_qubit:zero()
    end.

%% <Row| M |Col>
matrix(x, R, C) -> case R =/= C of true -> pq_qubit:one(); false -> pq_qubit:zero() end;
matrix(y, 1, 0) -> i();
matrix(y, 0, 1) -> neg(i());
matrix(y, _, _) -> pq_qubit:zero();
matrix(z, 0, 0) -> pq_qubit:one();
matrix(z, 1, 1) -> neg(pq_qubit:one());
matrix(z, _, _) -> pq_qubit:zero();
matrix(s, 0, 0) -> pq_qubit:one();
matrix(s, 1, 1) -> i();
matrix(s, _, _) -> pq_qubit:zero();
matrix(t, 0, 0) -> pq_qubit:one();
matrix(t, 1, 1) -> {{q, ?R0, ?R0}, {q, {1, 2}, {1, 2}}};
matrix(t, _, _) -> pq_qubit:zero();
matrix({phase, K}, R, C) -> matrix(phase_gate(K), R, C);
matrix(h, 1, 1) -> neg(r2());
matrix(h, _, _) -> r2().

phase_gate(1) -> z;
phase_gate(2) -> s;
phase_gate(3) -> t.

r2() -> {{q, ?R0, ?R0}, {q, {1, 2}, ?R0}}.
i() -> {{q, ?R0, ?R1}, {q, ?R0, ?R0}}.
neg(A) -> pq_qubit:mul(A, {{q, {-1, 1}, ?R0}, {q, ?R0, ?R0}}).
delta(I, I) -> pq_qubit:one();
delta(_, _) -> pq_qubit:zero().

bit(Index, N, Q) -> (Index bsr (N - 1 - Q)) band 1.

swapped(Index, N, A, B) ->
    Ba = bit(Index, N, A),
    Bb = bit(Index, N, B),
    case Ba =:= Bb of
        true -> Index;
        false -> Index bxor (1 bsl (N - 1 - A)) bxor (1 bsl (N - 1 - B))
    end.

%% the total probability, which every circuit must keep at 1
total(S, N) ->
    lists:foldl(fun(I, {Re, Rr}) ->
                        {X, Y} = pq_qubit:norm_sq(pq_qubit:amplitude(S, I)),
                        {pq_sym_exact:radd(Re, X), pq_sym_exact:radd(Rr, Y)}
                end, {?R0, ?R0}, lists:seq(0, (1 bsl N) - 1)).

%%% The circuits quanterall.com publishes (qsim/qsim/demos.py), with the probabilities their pages claim

published_bell_test() ->
    S = pq_qubit:run(pq_qubit:state(2), [{h, 0}, {cnot, 0, 1}]),
    ?assertEqual({{1, 2}, ?R0}, pq_qubit:probability(S, #{0 => 0, 1 => 0})),
    ?assertEqual({{1, 2}, ?R0}, pq_qubit:probability(S, #{0 => 1, 1 => 1})).

%% the published Grover is on two qubits and marks |11>, where one iteration finds it with certainty
published_grover_test() ->
    S = pq_qubit:run(pq_qubit:state(2), [{h, 0}, {h, 1}, {cz, 0, 1}, {h, 0}, {h, 1},
                                         {z, 0}, {z, 1}, {cz, 0, 1}, {h, 0}, {h, 1}]),
    ?assertEqual({?R1, ?R0}, pq_qubit:probability(S, #{0 => 1, 1 => 1})),
    [?assertEqual({?R0, ?R0}, pq_qubit:probability(S, #{0 => A, 1 => B}))
     || {A, B} <- [{0, 0}, {0, 1}, {1, 0}]].

%% Shor for N = 15, a = 7: counting q0..q2, work q3..q6, controlled multiplications, inverse QFT. The counting
%% register must read one of the four k with k/8 in {0, 1/4, 1/2, 3/4}, each with probability 1/4: the period 4,
%% from which gcd(7^2 +- 1, 15) gives 3 and 5. The inverse QFT's leading swap leaves the bits in reverse
%% significance, so k = 4 q2 + 2 q1 + q0.
published_shor15_test() ->
    Shor = [{h, 0}, {h, 1}, {h, 2}, {x, 3},
            {control, 0, {swap, 3, 4}}, {control, 0, {swap, 4, 5}}, {control, 0, {swap, 5, 6}},
            {cnot, 0, 3}, {cnot, 0, 4}, {cnot, 0, 5}, {cnot, 0, 6},
            {control, 1, {swap, 4, 6}}, {control, 1, {swap, 3, 5}},
            {swap, 0, 2}, {h, 0}, {control, 0, {phase, 1, -2}}, {h, 1},
            {control, 0, {phase, 2, -3}}, {control, 1, {phase, 2, -2}}, {h, 2}],
    S = pq_qubit:run(pq_qubit:state(7), Shor),
    [begin
         P = pq_qubit:probability(S, #{0 => Q0, 1 => Q1, 2 => Q2}),
         K = 4 * Q2 + 2 * Q1 + Q0,
         case K rem 2 of
             0 -> ?assertEqual({{1, 4}, ?R0}, P);          % k = 0, 2, 4, 6
             1 -> ?assertEqual({?R0, ?R0}, P)
         end
     end || Q0 <- [0, 1], Q1 <- [0, 1], Q2 <- [0, 1]],
    ?assertEqual({?R1, ?R0}, total(S, 7)).

%% the inverse phases the demos' cp(-pi/2) and cp(-pi/4) need
inverse_phase_test() ->
    Of = fun(Gs) -> pq_qubit:amplitudes(pq_qubit:run(pq_qubit:state(1), [{h, 0} | Gs])) end,
    ?assertEqual(Of([]), Of([{s, 0}, {phase, 0, -2}])),
    ?assertEqual(Of([]), Of([{t, 0}, {phase, 0, -3}])),
    ?assertEqual(Of([{z, 0}]), Of([{phase, 0, -1}])),
    ?assertEqual(Of([{phase, 0, -2}]), Of([{s, 0}, {z, 0}])).
