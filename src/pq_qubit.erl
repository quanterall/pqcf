%% Exact qubit circuits (decision record Q3): the state vector of a small qubit circuit in exact arithmetic, for the
%% published demos whose outcome probabilities are mathematics rather than measurement.
%%
%% An amplitude is an element of Q(i)[sqrt 2]: `{U, V}` stands for U + V sqrt(2) with U and V Gaussian rationals
%% (pq_sym_exact's {q, Re, Im}). The gate set of the demos closes in that ring, because every entry is a rational
%% multiple of 1, i, sqrt(2) or i sqrt(2): X, Y, Z, H, S, T, phase(k) (a turn of 2 pi / 2^k, k =< 3), CNOT, CZ,
%% SWAP, CCX, and `control/2` around any of them. Nothing is rounded, so a probability comes out as the number it is.
%%
%% - `state/1`, `state/2`: n qubits in |0..0>, or in a given basis state (qubit 0 is the leftmost bit);
%% - `apply/2`: one gate, `run/2`: a list of them;
%% - `amplitude/2`, `probability/2`: the amplitude of a basis state, and the probability of a pattern over a subset
%%   of the qubits (`#{Qubit => 0 | 1}`), as an exact element of Q[sqrt 2] (the sqrt 2 part is zero wherever the
%%   demos' probabilities are rational, which `rational/1` checks).
-module(pq_qubit).
-export([state/1, state/2, apply_gate/2, run/2, amplitudes/1, amplitude/2, probability/2, rational/1,
         zero/0, one/0, add/2, mul/2, conj/1, norm_sq/1, is_zero/1, entry/4, trace/2]).
-export_type([amp/0, state/0, gate/0]).

-type gaussian() :: {q, pq_sym_exact:rational(), pq_sym_exact:rational()}.
-type amp() :: {gaussian(), gaussian()}.                      % U + V sqrt(2)
-type state() :: #{qubits := non_neg_integer(), amps := #{non_neg_integer() => amp()}}.
-type gate() :: {x | y | z | h | s | t, non_neg_integer()}
              | {phase, non_neg_integer(), -3..3}
              | {cnot | cz | swap, non_neg_integer(), non_neg_integer()}
              | {ccx, non_neg_integer(), non_neg_integer(), non_neg_integer()}
              | {control, non_neg_integer(), gate()}.

%%% The matrix entries, and a run step by step (what pq_lean certifies)

%% <J| G |I> for a gate of the set, so a reader can check the gate against its textbook matrix and Lean the
%% arithmetic that follows from it
-spec entry(non_neg_integer(), gate(), non_neg_integer(), non_neg_integer()) -> amp().
entry(N, {control, C, G}, J, I) ->
    case {bit_of(I, N, C), bit_of(J, N, C)} of
        {1, 1} -> entry(N, G, J, I);
        {0, 0} -> case I =:= J of true -> one(); false -> zero() end;
        _ -> zero()
    end;
entry(N, {cnot, C, T}, J, I) -> entry(N, {control, C, {x, T}}, J, I);
entry(N, {cz, C, T}, J, I) -> entry(N, {control, C, {z, T}}, J, I);
entry(N, {ccx, A, B, T}, J, I) -> entry(N, {control, A, {control, B, {x, T}}}, J, I);
entry(N, {swap, A, B}, J, I) ->
    Ba = bit_of(I, N, A),
    Bb = bit_of(I, N, B),
    Swapped = case Ba =:= Bb of
                  true -> I;
                  false -> I bxor (1 bsl (N - 1 - A)) bxor (1 bsl (N - 1 - B))
              end,
    case Swapped =:= J of true -> one(); false -> zero() end;
entry(N, {phase, Q, K}, J, I) -> entry(N, {{phase, K}, Q}, J, I);
entry(N, {Kind, Q}, J, I) ->
    Mask = 1 bsl (N - 1 - Q),
    case I bxor J of
        0 -> keep(Kind, bit_of(I, N, Q));
        Mask -> flip(Kind, bit_of(I, N, Q));
        _ -> zero()
    end.

%% every state of a run, from the input to the output: [{Gate, StateBefore, StateAfter}]
-spec trace(state(), [gate()]) -> [{gate(), state(), state()}].
trace(S, Gates) ->
    {Steps, _} = lists:foldl(fun(G, {Acc, Cur}) ->
                                    Next = apply_gate(Cur, G),
                                    {[{G, Cur, Next} | Acc], Next}
                            end, {[], S}, Gates),
    lists:reverse(Steps).

%%% The ring Q(i)[sqrt 2]

-define(RZERO, {0, 1}).
-define(RONE, {1, 1}).

zero() -> {g(?RZERO, ?RZERO), g(?RZERO, ?RZERO)}.
one() -> {g(?RONE, ?RZERO), g(?RZERO, ?RZERO)}.

g(Re, Im) -> {q, Re, Im}.

%% Gaussian rational arithmetic on {q, Re, Im}
gadd({q, A, B}, {q, C, D}) -> g(pq_sym_exact:radd(A, C), pq_sym_exact:radd(B, D)).
gmul({q, A, B}, {q, C, D}) ->
    g(pq_sym_exact:rsub(pq_sym_exact:rmul(A, C), pq_sym_exact:rmul(B, D)),
      pq_sym_exact:radd(pq_sym_exact:rmul(A, D), pq_sym_exact:rmul(B, C))).
gscale({q, A, B}, R) -> g(pq_sym_exact:rmul(A, R), pq_sym_exact:rmul(B, R)).
gconj({q, A, B}) -> g(A, pq_sym_exact:rneg(B)).
gzero({q, {0, _}, {0, _}}) -> true;
gzero(_) -> false.

-spec add(amp(), amp()) -> amp().
add({U1, V1}, {U2, V2}) -> {gadd(U1, U2), gadd(V1, V2)}.

%% (U1 + V1 r)(U2 + V2 r) = (U1 U2 + 2 V1 V2) + (U1 V2 + V1 U2) r,  r = sqrt 2
-spec mul(amp(), amp()) -> amp().
mul({U1, V1}, {U2, V2}) ->
    {gadd(gmul(U1, U2), gscale(gmul(V1, V2), {2, 1})), gadd(gmul(U1, V2), gmul(V1, U2))}.

-spec conj(amp()) -> amp().
conj({U, V}) -> {gconj(U), gconj(V)}.

%% |a|^2 = a conj(a), which is real: {Re, Re of the sqrt 2 part} as an element of Q[sqrt 2]
-spec norm_sq(amp()) -> {pq_sym_exact:rational(), pq_sym_exact:rational()}.
norm_sq(A) ->
    {{q, Re, _}, {q, Rr, _}} = mul(A, conj(A)),
    {Re, Rr}.

-spec is_zero(amp()) -> boolean().
is_zero({U, V}) -> gzero(U) andalso gzero(V).

%% a rational, when the sqrt 2 part vanishes
-spec rational({pq_sym_exact:rational(), pq_sym_exact:rational()}) -> pq_sym_exact:rational() | {error, irrational}.
rational({R, {0, _}}) -> R;
rational(_) -> {error, irrational}.

%%% States

-spec state(non_neg_integer()) -> state().
state(N) -> state(N, 0).

-spec state(non_neg_integer(), non_neg_integer()) -> state().
state(N, Index) when N >= 0, Index >= 0, Index < (1 bsl N) -> #{qubits => N, amps => #{Index => one()}}.

-spec amplitudes(state()) -> #{non_neg_integer() => amp()}.
amplitudes(#{amps := A}) -> A.

-spec amplitude(state(), non_neg_integer()) -> amp().
amplitude(#{amps := A}, Index) -> maps:get(Index, A, zero()).

%% the probability of a pattern over some of the qubits, as an element of Q[sqrt 2]
-spec probability(state(), #{non_neg_integer() => 0 | 1}) -> {pq_sym_exact:rational(), pq_sym_exact:rational()}.
probability(#{qubits := N, amps := Amps}, Pattern) ->
    maps:fold(fun(Index, A, {Re, Rr}) ->
                      case matches(Index, N, Pattern) of
                          true ->
                              {X, Y} = norm_sq(A),
                              {pq_sym_exact:radd(Re, X), pq_sym_exact:radd(Rr, Y)};
                          false -> {Re, Rr}
                      end
              end, {?RZERO, ?RZERO}, Amps).

matches(Index, N, Pattern) ->
    maps:fold(fun(Q, Bit, Acc) -> Acc andalso bit_of(Index, N, Q) =:= Bit end, true, Pattern).

%% qubit 0 is the leftmost bit of the index, as the demos print their outcomes
bit_of(Index, N, Q) -> (Index bsr (N - 1 - Q)) band 1.

%%% Gates

-spec run(state(), [gate()]) -> state().
run(S, Gates) -> lists:foldl(fun(G, Acc) -> apply_gate(Acc, G) end, S, Gates).

-spec apply_gate(state(), gate()) -> state().
apply_gate(S, {control, C, G}) -> controlled(S, C, G);
apply_gate(#{qubits := N} = S, {cnot, C, T}) -> controlled(S#{qubits := N}, C, {x, T});
apply_gate(S, {cz, C, T}) -> controlled(S, C, {z, T});
apply_gate(S, {ccx, C1, C2, T}) -> controlled(S, C1, {control, C2, {x, T}});
apply_gate(S, {swap, A, B}) -> run(S, [{cnot, A, B}, {cnot, B, A}, {cnot, A, B}]);
apply_gate(S, {Kind, Q}) -> single(S, Q, Kind);
apply_gate(S, {phase, Q, K}) -> single(S, Q, {phase, K}).

%% a one-qubit gate as the pair of amplitudes it maps |0>, |1> to
single(#{qubits := N, amps := Amps} = S, Q, Kind) ->
    New = maps:fold(fun(Index, A, Acc) ->
                            Bit = bit_of(Index, N, Q),
                            Flip = Index bxor (1 bsl (N - 1 - Q)),
                            lists:foldl(fun({Target, Factor}, M) ->
                                                case is_zero(Factor) of
                                                    true -> M;
                                                    false ->
                                                        Term = mul(A, Factor),
                                                        maps:update_with(Target, fun(P) -> add(P, Term) end, Term, M)
                                                end
                                        end, Acc, [{Index, keep(Kind, Bit)}, {Flip, flip(Kind, Bit)}])
                    end, #{}, Amps),
    S#{amps := prune(New)}.

%% the entry that keeps the bit, and the entry that flips it, for bit = 0 or 1
keep({phase, _}, 0) -> one();
keep({phase, K}, 1) -> turn(K);
keep(h, 0) -> inv_sqrt2();
keep(h, 1) -> neg(inv_sqrt2());           % H |1> = (|0> - |1>)/sqrt 2: the minus stays on |1>
keep(x, _) -> zero();
keep(y, _) -> zero();
keep(z, 0) -> one();
keep(z, 1) -> neg(one());
keep(s, 0) -> one();
keep(s, 1) -> imag();
keep(t, 0) -> one();
keep(t, 1) -> turn(3).

flip(x, _) -> one();
flip(y, 0) -> imag();                     % Y |0> = i |1>
flip(y, 1) -> neg(imag());                % Y |1> = -i |0>
flip(h, _) -> inv_sqrt2();
flip(z, _) -> zero();
flip(s, _) -> zero();
flip(t, _) -> zero();
flip({phase, _}, _) -> zero().

%% a turn of 2 pi / 2^K on |1>: K = 1 is -1 (Z), K = 2 is i (S), K = 3 is (1 + i)/sqrt 2 (T); a negative K is the
%% inverse turn, the complex conjugate (S dagger, T dagger)
turn(1) -> neg(one());
turn(-1) -> neg(one());
turn(2) -> imag();
turn(-2) -> neg(imag());
turn(3) -> {g(?RZERO, ?RZERO), g({1, 2}, {1, 2})};          % (1 + i) sqrt 2 / 2
turn(-3) -> {g(?RZERO, ?RZERO), g({1, 2}, {-1, 2})}.        % (1 - i) sqrt 2 / 2

inv_sqrt2() -> {g(?RZERO, ?RZERO), g({1, 2}, ?RZERO)}.      % sqrt 2 / 2
imag() -> {g(?RZERO, ?RONE), g(?RZERO, ?RZERO)}.
neg({U, V}) -> {gscale(U, {-1, 1}), gscale(V, {-1, 1})}.

%% a gate on T only where qubit C is 1
controlled(#{qubits := N, amps := Amps} = S, C, G) ->
    {On, Off} = maps:fold(fun(Index, A, {Yes, No}) ->
                                  case bit_of(Index, N, C) of
                                      1 -> {Yes#{Index => A}, No};
                                      0 -> {Yes, No#{Index => A}}
                                  end
                          end, {#{}, #{}}, Amps),
    #{amps := Moved} = apply_gate(S#{amps := On}, G),
    S#{amps := prune(maps:merge_with(fun(_, P, Q) -> add(P, Q) end, Off, Moved))}.

prune(Amps) -> maps:filter(fun(_, A) -> not is_zero(A) end, Amps).
