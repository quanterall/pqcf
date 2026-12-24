%% The demos' outcome probabilities, exactly and certified (pq_qubit, pq_lean; decision record Q3).
%%
%% The probabilities quanterall.com publishes for its demo circuits are mathematics, not measurement: PQCF runs the
%% circuits in exact arithmetic over Q(i)[sqrt 2] and Lean checks both the run, gate by gate, and the probability
%% that follows from the amplitudes.
%%
%%   LEAN_CHECK_SRC=../erlang-lean4 DEMO=qubit_demos sh examples/lean/run.sh
-module(qubit_demos).
-export([main/1]).

main(Node) ->
    ok = io:setopts([{encoding, unicode}]),
    Opts = #{checker => case Node of local -> local; none -> none; _ -> {node, Node} end, timeout => 900000},
    Hs = [{h, 0}, {h, 1}, {h, 2}],
    Ccz = [{h, 2}, {ccx, 0, 1, 2}, {h, 2}],
    Oracle = [{x, 1}] ++ Ccz ++ [{x, 1}],
    Diffusion = Hs ++ [{x, 0}, {x, 1}, {x, 2}] ++ Ccz ++ [{x, 0}, {x, 1}, {x, 2}] ++ Hs,
    Grover = Hs ++ Oracle ++ Diffusion ++ Oracle ++ Diffusion,
    Bell = [{h, 0}, {cnot, 0, 1}],
    Ghz = [{h, 0}, {cnot, 0, 1}, {cnot, 1, 2}],
    % the state to teleport is T H |0>; qubits 1 and 2 share a Bell pair; qubits 0 and 1 are measured
    Tele = [{h, 0}, {t, 0}, {h, 1}, {cnot, 1, 2}, {cnot, 0, 1}, {h, 0}],
    % the published two-qubit Grover marks |11>, where one iteration finds it with certainty
    Grover2 = [{h, 0}, {h, 1}, {cz, 0, 1}, {h, 0}, {h, 1}, {z, 0}, {z, 1}, {cz, 0, 1}, {h, 0}, {h, 1}],
    Runs = [{"Bell pair (published)", 2, Bell, #{0 => 0, 1 => 0}},
            {"GHZ state", 3, Ghz, #{0 => 1, 1 => 1, 2 => 1}},
            {"Grover on two qubits (published)", 2, Grover2, #{0 => 1, 1 => 1}},
            {"teleportation of a T phase, outcome 00", 3, Tele, #{0 => 0, 1 => 0}}],
    [begin
         show(io_lib:format("~s: the run, ~p gates", [Name, length(Gates)]), pq_lean:qubit_run(N, Gates, Opts)),
         show(io_lib:format("~s: P = ~s", [Name, show_prob(N, Gates, Pattern)]),
              pq_lean:qubit_probability(N, Gates, Pattern, Opts))
     end || {Name, N, Gates, Pattern} <- Runs],
    % Grover: the whole 43-gate run, and the probability of the marked state after two iterations
    show("Grover on three qubits, two iterations: the run, 43 gates",
         pq_lean:qubit_run(3, Grover, Opts#{timeout => 1800000})),
    show(io_lib:format("Grover on three qubits, two iterations: P(|101>) = ~s",
                       [show_prob(3, Grover, #{0 => 1, 1 => 0, 2 => 1})]),
         pq_lean:qubit_probability(3, Grover, #{0 => 1, 1 => 0, 2 => 1}, Opts)),
    % Shor for N = 15, a = 7 (published): the counting register reads one of four values, each with probability a
    % quarter, which is the period 4 and so the factors 3 and 5. Seven qubits, so the run certificate is out of
    % reach, but each probability is one identity.
    Shor = [{h, 0}, {h, 1}, {h, 2}, {x, 3},
            {control, 0, {swap, 3, 4}}, {control, 0, {swap, 4, 5}}, {control, 0, {swap, 5, 6}},
            {cnot, 0, 3}, {cnot, 0, 4}, {cnot, 0, 5}, {cnot, 0, 6},
            {control, 1, {swap, 4, 6}}, {control, 1, {swap, 3, 5}},
            {swap, 0, 2}, {h, 0}, {control, 0, {phase, 1, -2}}, {h, 1},
            {control, 0, {phase, 2, -3}}, {control, 1, {phase, 2, -2}}, {h, 2}],
    [show(io_lib:format("Shor 15: counting register ~p~p~p (k = ~p), P = ~s",
                        [Q0, Q1, Q2, 4 * Q2 + 2 * Q1 + Q0, show_prob(7, Shor, #{0 => Q0, 1 => Q1, 2 => Q2})]),
          pq_lean:qubit_probability(7, Shor, #{0 => Q0, 1 => Q1, 2 => Q2}, Opts))
     || {Q0, Q1, Q2} <- [{0, 0, 0}, {0, 1, 0}, {0, 0, 1}, {0, 1, 1}, {1, 0, 0}]],   % the four k, and an odd k at zero
    % a probability wrong in the last digit is rejected
    case pq_lean:identity({mul, [{rat, 1, 4}, {pow, {sym, s}, 2}]}, {rat, 1, 3}, Opts#{name => <<"pqcf_wrong">>}) of
        {ok, #{verdict := V}} -> io:format("== a wrong probability -> ~p~n", [maps:get(status, V)]);
        {ok, _} -> io:format("== a wrong probability -> not checked~n")
    end.

show_prob(N, Gates, Pattern) ->
    S = pq_qubit:run(pq_qubit:state(N), Gates),
    case pq_qubit:rational(pq_qubit:probability(S, Pattern)) of
        {error, irrational} ->
            {R0, R1} = pq_qubit:probability(S, Pattern),
            io_lib:format("~s + ~s sqrt(2)", [pq_qec:decimal_string(R0, 6), pq_qec:decimal_string(R1, 6)]);
        {Num, 1} -> io_lib:format("~p", [Num]);
        {Num, Den} -> io_lib:format("~p/~p", [Num, Den])
    end.

show(Title, {ok, #{source := Src, verdict := V}}) ->
    io:format("== ~s~n   Lean source ~p bytes -> ~p (~p ms)~n",
              [Title, byte_size(Src), maps:get(status, V), maps:get(elapsed_ms, V)]),
    [io:format("   ~ts~n", [M]) || #{message := M} <- lists:sublist(maps:get(errors, V, []), 1)];
show(Title, {ok, #{source := Src}}) ->
    io:format("== ~s~n   Lean source ~p bytes, not checked~n", [Title, byte_size(Src)]).
