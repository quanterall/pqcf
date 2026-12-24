%% Linear optics in closed form, exactly and certified (pq_radical, pq_lean:radical_identity/5; decision record Q4).
%%
%% - KLM's NS gate (Knill, Laflamme & Milburn, Nature 409, 46 (2001), Eq. 9; https://arxiv.org/abs/quant-ph/0006088):
%%   the matrix is orthogonal, its nested radical denests, and the heralded amplitudes for 0, 1, 2 photons are 1/2,
%%   1/2, -1/2, so the gate succeeds with probability exactly 1/4 and the CZ built from two of them with 1/16;
%% - the Hong-Ou-Mandel coincidence through a beamsplitter of transmissivity T is (1 - 2T)^2, zero at T = 1/2;
%% - an inefficient detector's POVM is complete: Σ_k C(n, k) η^k (1 - η)^(n - k) = 1.
%%
%%   LEAN_CHECK_SRC=../erlang-lean4 DEMO=linear_optics sh examples/lean/run.sh
%%   detector: main(none, "out.json") writes the exact values and the Lean sources without checking them
-module(linear_optics).
-export([main/1, main/2]).

main(Node) -> main(Node, "/tmp/linear-optics-exact.json").

main(Node, Out) ->
    ok = io:setopts([{encoding, unicode}]),
    Opts = #{checker => case Node of local -> local; none -> none; _ -> {node, Node} end},
    Certs = klm(Opts) ++ hom(Opts) ++ povm(Opts),
    [show(Title, R) || {Title, R} <- Certs],
    ok = file:write_file(Out, values()),
    io:format("~s written~n", [Out]).

%%% KLM's NS gate, in Q(2^(1/4))

c(Q) -> pq_radical:const(Q, 1).
s(K) -> pq_radical:product(lists:duplicate(K, pq_radical:var(1, 1)), 1).
tower() -> [{4, c(2)}].

%% each entry as {polynomial, the expression a reader sees}
entries() ->
    S = {sym, s},
    Half = {c({1, 2}), {rat, 1, 2}},
    Q = {pq_radical:scale(s(3), {1, 2}), {mul, [{rat, 1, 2}, {pow, S, 3}]}},                      % 2^(-1/4)
    M = {pq_radical:sub(c({1, 2}), pq_radical:scale(s(2), {1, 2})),
         {add, [{rat, 1, 2}, {mul, [{rat, -1, 2}, {pow, S, 2}]}]}},                               % 1/2 - 1/sqrt 2
    T = {pq_radical:sub(s(1), pq_radical:scale(s(3), {1, 2})),
         {add, [S, {mul, [{rat, -1, 2}, {pow, S, 3}]}]}},                                         % sqrt(3/sqrt 2 - 2)
    A = {pq_radical:sub(c(1), s(2)), {add, [1, {mul, [-1, {pow, S, 2}]}]}},                       % 1 - sqrt 2
    D = {pq_radical:sub(s(2), c({1, 2})), {add, [{pow, S, 2}, {rat, -1, 2}]}},                    % sqrt 2 - 1/2
    [[A, Q, T], [Q, Half, M], [T, M, D]].

klm(Opts) ->
    U = entries(),
    At = fun(I, J) -> lists:nth(J + 1, lists:nth(I + 1, U)) end,
    Orth = [{io_lib:format("KLM matrix: row ~p . row ~p = ~p", [I, J, case I of J -> 1; _ -> 0 end]),
             radical(dot(lists:nth(I + 1, U), lists:nth(J + 1, U)), c(case I of J -> 1; _ -> 0 end),
                     #{name => iolist_to_binary(io_lib:format("klm_orthogonal_~p~p", [I, J]))}, Opts)}
            || I <- [0, 1, 2], J <- [0, 1, 2], I =< J],
    {Tp, Te} = At(0, 2),
    Denest = {"KLM's nested radical denests: (2^(1/4) - 2^(-1/4))^2 = 3/sqrt 2 - 2",
              pq_lean:radical_identity(pq_radical:mul(Tp, Tp), pq_radical:sub(pq_radical:scale(s(2), {3, 2}), c(2)),
                                       tower(), [s], Opts#{name => <<"klm_denesting">>,
                                                           lhs => {pow, Te, 2}})},
    % heralded amplitudes: ancilla |1, 0> in and out, the signal in mode 0; rows and columns are the photons' modes
    Amp = fun(Nph, Want) ->
                  Modes = lists:duplicate(Nph, 0) ++ [1],
                  M = [[At(R, C) || C <- Modes] || R <- Modes],
                  {io_lib:format("NS gate, ~p photon(s): permanent = ~s (amplitude ~s)",
                                 [Nph, fmt(Want), fmt(pq_sym_exact:rmul(Want, {1, factorial(Nph)}))]),
                   radical(permanent(M), c(Want),
                           #{name => iolist_to_binary(io_lib:format("klm_ns_amplitude_~p", [Nph]))}, Opts)}
          end,
    Orth ++ [Denest, Amp(0, {1, 2}), Amp(1, {1, 2}), Amp(2, {-1, 1})].

radical({P, E}, Want, Extra, Opts) ->
    pq_lean:radical_identity(P, Want, tower(), [s], maps:merge(Opts, Extra#{lhs => E})).

dot(Row1, Row2) ->
    {pq_radical:sum([pq_radical:mul(P1, P2) || {{P1, _}, {P2, _}} <- lists:zip(Row1, Row2)], 1),
     {add, [{mul, [E1, E2]} || {{_, E1}, {_, E2}} <- lists:zip(Row1, Row2)]}}.

%% the permanent as a polynomial and as the sum over permutations of the entries
permanent(M) ->
    Idx = lists:seq(1, length(M)),
    Terms = [[lists:nth(C, lists:nth(R, M)) || {R, C} <- lists:zip(Idx, P)] || P <- perms(Idx)],
    {pq_radical:sum([pq_radical:product([X || {X, _} <- T], 1) || T <- Terms], 1),
     {add, [{mul, [E || {_, E} <- T]} || T <- Terms]}}.

perms([]) -> [[]];
perms(L) -> [[H | T] || H <- L, T <- perms(L -- [H])].

factorial(0) -> 1;
factorial(N) -> N * factorial(N - 1).

%%% Hong-Ou-Mandel: a = sqrt T, b = sqrt(1 - T), the beamsplitter [[a, b], [b, -a]]

hom(Opts) ->
    N = 3,
    T = pq_radical:var(1, N), A = pq_radical:var(2, N), B = pq_radical:var(3, N),
    One = pq_radical:const(1, N),
    Tower = [free, {2, T}, {2, pq_radical:sub(One, T)}],
    Perm = pq_radical:add(pq_radical:mul(A, pq_radical:scale(A, -1)), pq_radical:mul(B, B)),
    Lin = pq_radical:sub(One, pq_radical:scale(T, 2)),
    [{"HOM: the coincidence probability through transmissivity T is (1 - 2T)^2",
      pq_lean:radical_identity(pq_radical:mul(Perm, Perm), pq_radical:mul(Lin, Lin), Tower, [tr, a, b],
                               Opts#{name => <<"hom_coincidence">>,
                                     lhs => {pow, {add, [{mul, [{sym, a}, {mul, [-1, {sym, a}]}]},
                                                         {mul, [{sym, b}, {sym, b}]}]}, 2}})}].

%%% An inefficient detector: Eqs. 80-81 of the review, binomial thinning of n photons with efficiency η

povm(Opts) ->
    [{io_lib:format("detector POVM complete for n = ~p", [Nph]),
      pq_lean:identity({add, [{mul, [binom(Nph, K), pw({sym, eta}, K), pw({add, [1, {mul, [-1, {sym, eta}]}]}, Nph - K)]}
                              || K <- lists:seq(0, Nph)]}, 1,
                       Opts#{name => iolist_to_binary(io_lib:format("povm_complete_~p", [Nph]))})}
     || Nph <- [1, 2, 3, 4]].

binom(N, K) -> factorial(N) div (factorial(K) * factorial(N - K)).
pw(_, 0) -> 1;
pw(X, 1) -> X;
pw(X, K) -> {pow, X, K}.

%%% The exact values, for the quantum repository

values() ->
    <<"{\n \"what\": \"closed forms of the photonic checks, computed by PQCF (pq_radical) and stated as Lean 4 "
      "theorems (pq_lean:radical_identity/5, pq_lean:identity/3)\",\n"
      " \"klm_ns\": {\"heralded_amplitudes\": {\"0\": \"1/2\", \"1\": \"1/2\", \"2\": \"-1/2\"}, \"success\": \"1/4\",\n"
      "   \"matrix_field\": \"Q(2^(1/4))\", \"nested_radical\": \"sqrt(3/sqrt(2) - 2) = 2^(1/4) - 2^(-1/4)\",\n"
      "   \"second_beamsplitter_angle\": \"arccos(sqrt(2) - 1) = 65.5301994792978 degrees\"},\n"
      " \"klm_cz\": {\"success\": \"1/16\", \"why\": \"two NS gates, each heralded with probability 1/4\"},\n"
      " \"hom\": {\"coincidence\": \"(1 - 2T)^2\", \"at_balanced_beamsplitter\": \"0\"},\n"
      " \"detector_povm\": {\"complete\": \"sum_k C(n,k) eta^k (1 - eta)^(n-k) = 1\", \"checked_for_n\": [1, 2, 3, 4]}\n}\n">>.

fmt({N, 1}) -> integer_to_list(N);
fmt({N, D}) -> io_lib:format("~p/~p", [N, D]).

show(Title, {ok, #{source := Src, verdict := V}}) ->
    io:format("== ~s~n   Lean source ~p bytes -> ~p (~p ms)~n", [Title, byte_size(Src), maps:get(status, V),
                                                               maps:get(elapsed_ms, V)]);
show(Title, {ok, #{source := Src}}) ->
    io:format("== ~s~n   Lean source ~p bytes, not checked~n", [Title, byte_size(Src)]);
show(Title, Error) ->
    io:format("== ~s~n   ~p~n", [Title, Error]).
