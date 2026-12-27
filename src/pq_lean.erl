%% PQCF's results certified by Lean 4 (through lean-check, a separate application: Lean 4 + Mathlib behind a pool
%% of supervised workers). PQCF stays the fast, untrusted solver; for a result it writes a Lean statement a reader
%% can check by eye and a proof Lean checks by machine.
%%
%%   factor(E)            the factorisation of pq_symbolic:factor/1:  forall x y .. : Q,  E = c * F1^m1 * ..   (ring)
%%   gcd(A, B)            the gcd of pq_symbolic:gcd/2 with its cofactors:  A = G * A' /\ B = G * B'          (ring)
%%                        (G a common divisor with these cofactors; that it is the greatest is not certified)
%%   linear(Rows, X)      an exact solution of a linear system, Rows = [{[a_i1, .., a_in], b_i}]:
%%                        a_i1 x_1 + .. + a_in x_n = b_i for every row, in exact rationals                    (norm_num)
%%   detector_rate(Ps)    pq_qec:rate/1's firing probability of one detector of an error model, from the
%%                        probabilities of the mechanisms that flip it: (1 - Π(1 - 2p_e))/2 = r               (norm_num)
%%   detector_total(Rs)   pq_qec:total/1's expected detection events per shot: Σ r_i = T                      (norm_num)
%%   identity(L, R)       any two canonical expressions are equal (reflection when the coefficients are
%%                        integers, else a tactic); Opts: name, tactic                                 (kernel / ring)
%%   repetition_failure(D) pq_qec's enumeration over the 2^d error patterns equals its binomial closed form, as
%%                        polynomials in p, so for every p and not only at the sampled points      (kernel / ring)
%%   binomial_test(K, N)  pq_mc:binomial_test_half/2's p-value: twice the smaller tail of Binomial(N, 1/2) is the
%%                        rational PQCF reports (the published value is min(1, that))                   (norm_num)
%%   qubit_run(N, Gates)  pq_qubit's run of a qubit circuit, gate by gate: every amplitude after a gate is the
%%                        stated combination of the amplitudes before it, with the gate's matrix entries written
%%                        out. The amplitudes live in Q(i)[sqrt 2], so the identities are polynomials in two
%%                        variables s and j and the relations s^2 = 2 and j^2 = -1 are carried as cofactors, which
%%                        Lean checks along with the arithmetic (the M3 method)                      (kernel / ring)
%%   qubit_probability(N, Gates, Pattern)  the same run's outcome probability as the sum of |amplitude|^2 over the
%%                        matching basis states                                                     (kernel / ring)
%%   decoding(Graph, Fired, Correction)  pq_matching:correct/2's correction explains the syndrome, is made of the graph's edges and has
%%                        the stated weight, and no correction made of them is lighter: the general theorem about odd cuts is proved in
%%                        the source, and the kernel checks this instance's packing                        (decide +kernel)
%%   radical_identity(L, R, Tower, Names)  an identity between numbers built from radicals (pq_radical): over ℝ,
%%                        given the tower's relations as hypotheses (s^4 = 2, t^2 = 3/2 s^2 - 2, ..), L = R, by a
%%                        linear combination of those relations whose coefficients PQCF computes (method M3)
%%                                                                                       (linear_combination)
%%
%% Each returns {ok, #{source => LeanSource, verdict => Verdict}} with lean-check's verdict, or {ok, #{source => ..}}
%% when no checker is asked for (Opts: checker => local | {node, Node} | none, default local when lean_check is
%% loaded, else none), or {error, Why}. PQCF does not depend on lean-check at build time.
-module(pq_lean).
-export([factor/1, factor/2, gcd/2, gcd/3, linear/2, linear/3, detector_rate/1, detector_rate/2,
         detector_total/1, detector_total/2, identity/2, identity/3, repetition_failure/1,
         repetition_failure/2, binomial_test/2, binomial_test/3, qubit_run/2, qubit_run/3,
         qubit_probability/3, qubit_probability/4, decoding/3, decoding/4, radical_identity/4, radical_identity/5, to_lean/1,
         check/2, cert_term/2]).

%%% Certificates

factor(E) -> factor(E, #{}).
factor(E, Opts) ->
    case pq_symbolic:factor(E) of
        {ok, {C, Fs}} ->
            Rhs = {mul, [C | [case M of 1 -> F; _ -> {pow, F, M} end || {F, M} <- Fs]]},
            Src = identities(<<"pqcf_factor">>, [{E, Rhs}], <<"ring">>, Opts),
            check(Src, Opts);
        Err -> Err
    end.

gcd(A, B) -> gcd(A, B, #{}).
gcd(A, B, Opts) ->
    case pq_symbolic:gcd(A, B) of
        {ok, G} ->
            case {cofactor(A, G), cofactor(B, G)} of
                {{ok, Ca}, {ok, Cb}} ->
                    Src = identities(<<"pqcf_gcd">>, [{A, {mul, [G, Ca]}}, {B, {mul, [G, Cb]}}],
                                     <<"constructor <;> ring">>, Opts),
                    check(Src, Opts);
                _ -> {error, {pq_lean, cofactor}}
            end;
        Err -> Err
    end.

%% A / G as a polynomial
cofactor(_, 0) -> {error, zero_gcd};
cofactor(A, G) -> pq_symbolic:cancel({mul, [A, {pow, G, -1}]}).

linear(Rows, X) -> linear(Rows, X, #{}).
linear(Rows, X, Opts) ->
    Eqs = [eq({add, [{mul, [num(Aij), num(Xj)]} || {Aij, Xj} <- lists:zip(As, X)]}, num(B)) || {As, B} <- Rows],
    Src = theorem(<<"pqcf_linear">>, [], Eqs, <<"norm_num">>),
    check(Src, Opts).

%% FR-Q01 certified: the detector's firing probability from the mechanisms that flip it. Ps are exact rationals,
%% as pq_qec:from_dem/1 reads them from the model; the statement repeats them, so a reader checks the mechanism list
%% and Lean checks the arithmetic.
%% Opts may carry claim => Rational: the value to certify instead of PQCF's own, which is how a wrong result is
%% shown to be rejected.
detector_rate(Ps) -> detector_rate(Ps, #{}).
detector_rate(Ps, Opts) ->
    Qs = [num(P) || P <- Ps],
    R = maps:get(claim, Opts, pq_qec:rate([rat_of(Q) || Q <- Qs])),
    Lhs = {mul, [{rat, 1, 2}, {add, [1, {mul, [-1, {mul, [{add, [1, {mul, [-2, Q]}]} || Q <- Qs]}]}]}]},
    check(theorem(<<"pqcf_detector_rate">>, [], [eq(Lhs, num(R))], <<"norm_num">>), Opts).

%% FR-Q03 certified: the expected number of detection events per shot is the sum of the rates (the detectors are
%% correlated; the expectation is not)
detector_total(Rs) -> detector_total(Rs, #{}).
detector_total(Rs, Opts) ->
    Qs = [num(R) || R <- Rs],
    T = maps:get(claim, Opts, lists:foldl(fun(Q, A) -> pq_sym_exact:radd(A, rat_of(Q)) end,
                                          pq_sym_exact:rat(0, 1), Qs)),
    check(theorem(<<"pqcf_detector_total">>, [], [eq({add, Qs}, num(T))], <<"norm_num">>), Opts).

%% Any identity between two canonical expressions. Opts: name => Binary (the theorem's name), tactic => Binary (the
%% proof for the statement over ℚ; the default is norm_num for an identity between numbers and ring where symbols
%% appear). Integer coefficients take the reflective path (PqcfCert, decided by Lean's kernel), which scales.
identity(L, R) -> identity(L, R, #{}).
identity(L, R, Opts) ->
    Name = maps:get(name, Opts, <<"pqcf_identity">>),
    Tactic = maps:get(tactic, Opts, case vars([L, R]) of [] -> <<"norm_num">>; _ -> <<"ring">> end),
    check(identities(Name, [{L, R}], Tactic, Opts), Opts).

%% FR-Q05 and FR-Q06 certified: the enumeration over the error patterns and the binomial closed form are the same
%% polynomial in p. A statement about every p, where the published sweep compares the two at 22 values of it.
repetition_failure(D) -> repetition_failure(D, #{}).
repetition_failure(D, Opts) ->
    identity(pq_qec:repetition_failure(D), pq_qec:repetition_failure_binomial(D),
             Opts#{name => <<"pqcf_repetition_failure">>}).

%% FR-M02 certified: twice the smaller tail of Binomial(N, 1/2) at K, as a sum of the exact point probabilities.
%% PQCF's p-value is that value capped at 1; the cap is a definition, the sum is the content. The statement lists
%% every point probability, so it grows with the smaller tail: it is written while that tail has at most max_terms
%% (256) of them, and refused above, where a reader could check the list against nothing and the source would run to
%% megabytes. The p-value itself stays exact at any N; a compact certificate for large N (the decision p < alpha,
%% rather than the value) is the decision record's next step.
binomial_test(K, N) -> binomial_test(K, N, #{}).
binomial_test(K, N, Opts) when K >= 0, K =< N ->
    M = min(K, N - K),
    case M + 1 > maps:get(max_terms, Opts, 256) of
        true -> {error, {pq_lean, {certificate_too_large, M + 1}}};
        false ->
            {S, Cs} = pq_mc:tail_sum(M, N),
            Terms = [num(pq_sym_exact:rat(C, 1 bsl N)) || C <- Cs],
            Doubled = pq_sym_exact:rat(2 * S, 1 bsl N),
            identity({mul, [2, {add, Terms}]}, num(Doubled),
                     Opts#{name => <<"pqcf_binomial_test">>, tactic => <<"norm_num">>})
    end.

%%% Identities over a tower of radicals (FR-R01, decision record Q4, method M3)

%% L and R are pq_radical polynomials over the tower, whose variables are named Names in order. The theorem is stated
%% over ℝ with each relation as a hypothesis, so it says what is meant - wherever the variables satisfy the
%% relations, L = R - and `linear_combination` proves it from PQCF's cofactors: L - R = Σ C_k (x_k^d_k - R_k), which
%% Lean confirms by ring. Opts: name => Binary; lhs => Expression, the left side as the reader should see it (a
%% permanent of matrix entries, say) rather than expanded - Lean's ring makes the two agree, or the proof fails; and
%% the usual checker options.
radical_identity(L, R, Tower, Names) -> radical_identity(L, R, Tower, Names, #{}).
radical_identity(L, R, Tower, Names, Opts) ->
    case pq_radical:reduce(pq_radical:sub(L, R), Tower) of
        {Rem, Cs} when map_size(Rem) =:= 0 ->
            Name = maps:get(name, Opts, <<"pqcf_radical_identity">>),
            N = length(Names),
            Hyps = [[" (h", integer_to_list(K), " : ", ident(V), " ^ ", integer_to_list(D), " = ",
                     to_real(pq_radical:to_expr(Rk, Names)), ")"]
                    || {K, V, {D, Rk}} <- lists:zip3(lists:seq(1, N), Names, Tower)],   % free variables: none
            Combination = lists:join(" + ", [["(", to_real(pq_radical:to_expr(C, Names)), ") * h", integer_to_list(K)]
                                             || {K, C} <- lists:zip(lists:seq(1, N), Cs), map_size(C) > 0]),
            Proof = case Combination of [] -> "linear_combination"; _ -> ["linear_combination ", Combination] end,
            Body = unicode:characters_to_binary(
                     ["theorem ", Name, " (", lists:join(" ", [ident(V) || V <- Names]), " : ℝ)", Hyps, " :
    ",
                      to_real(maps:get(lhs, Opts, pq_radical:to_expr(L, Names))), " = ",
                      to_real(pq_radical:to_expr(R, Names)),
                      " := by
  ", Proof, "
"]),
            Depth = max(512, 2 * byte_size(Body)),
            Src = <<"set_option maxHeartbeats 0 in
set_option maxRecDepth ", (integer_to_binary(Depth))/binary,
                    " in
", Body/binary>>,
            check(Src, Opts);
        {Rem, _} ->
            {error, {pq_lean, {not_an_identity, Rem}}}
    end.

%% an expression as Lean source over ℝ: the rationals cast to ℝ, which to_lean/1 casts to ℚ
to_real(N) when is_integer(N), N >= 0 -> integer_to_list(N);
to_real(N) when is_integer(N) -> ["(", integer_to_list(N), ")"];
to_real({rat, N, D}) -> ["((", integer_to_list(N), " : ℝ) / ", integer_to_list(D), ")"];
to_real({sym, X}) -> ident(X);
to_real({add, []}) -> "0";
to_real({mul, []}) -> "1";
to_real({add, L}) -> ["(", lists:join(" + ", [to_real(T) || T <- L]), ")"];
to_real({mul, L}) -> ["(", lists:join(" * ", [to_real(T) || T <- L]), ")"];
to_real({pow, X, K}) when is_integer(K), K >= 0 -> ["(", to_real(X), " ^ ", integer_to_list(K), ")"].

%%% Qubit circuits (FR-U01, decision record Q3)

%% The amplitudes are elements of Q(i)[sqrt 2]. Writing j for the imaginary unit and s for sqrt 2, every identity
%% here is a polynomial in s and j with rational coefficients, true because s^2 = 2 and j^2 = -1; PQCF provides the
%% cofactors of those two relations and Lean checks the whole identity, so nothing about the ring is assumed.
qubit_run(N, Gates) -> qubit_run(N, Gates, #{}).
qubit_run(N, Gates, Opts) ->
    Steps = pq_qubit:trace(pq_qubit:state(N, maps:get(input, Opts, 0)), Gates),
    Pairs = lists:append([step_pairs(N, G, Before, After) || {G, Before, After} <- Steps]),
    check(identities(<<"pqcf_qubit_run">>, Pairs, <<"ring">>, Opts), Opts).

%% the probability of a pattern over some qubits, as the sum of the squared moduli of the matching amplitudes
qubit_probability(N, Gates, Pattern) -> qubit_probability(N, Gates, Pattern, #{}).
qubit_probability(N, Gates, Pattern, Opts) ->
    S = pq_qubit:run(pq_qubit:state(N, maps:get(input, Opts, 0)), Gates),
    P = pq_qubit:probability(S, Pattern),
    Terms = [pmul(amp_poly(pq_qubit:amplitude(S, I)), amp_poly(pq_qubit:conj(pq_qubit:amplitude(S, I))))
             || I <- lists:seq(0, (1 bsl N) - 1), matches(I, N, Pattern)],
    Lhs = lists:foldl(fun padd/2, #{}, Terms),
    check(identities(<<"pqcf_qubit_probability">>, [pair(Lhs, real_poly(P))], <<"ring">>, Opts), Opts).

matches(Index, N, Pattern) ->
    maps:fold(fun(Q, Bit, Acc) -> Acc andalso ((Index bsr (N - 1 - Q)) band 1) =:= Bit end, true, Pattern).

%% one identity per basis state of one gate: sum_i <j|G|i> a_i = a'_j
step_pairs(N, G, Before, After) ->
    Size = 1 bsl N,
    [begin
         Terms = [pmul(amp_poly(pq_qubit:entry(N, G, J, I)), amp_poly(pq_qubit:amplitude(Before, I)))
                  || I <- lists:seq(0, Size - 1),
                     not pq_qubit:is_zero(pq_qubit:entry(N, G, J, I)),
                     not pq_qubit:is_zero(pq_qubit:amplitude(Before, I))],
         pair(lists:foldl(fun padd/2, #{}, Terms), amp_poly(pq_qubit:amplitude(After, J)))
     end || J <- lists:seq(0, Size - 1)].

%% Lhs = Rhs + Q1 (s^2 - 2) + Q2 (j^2 + 1), with the cofactors from reducing Lhs - Rhs
pair(Lhs, Rhs) ->
    {Q1, Q2, Rest} = reduce(psub(Lhs, Rhs)),
    case maps:size(Rest) of
        0 -> {expr(Lhs), {add, [expr(Rhs), {mul, [expr(Q1), {add, [{pow, {sym, s}, 2}, -2]}]},
                                {mul, [expr(Q2), {add, [{pow, {sym, j}, 2}, 1]}]}]}};
        _ -> error({pq_lean, {qubit_identity_fails, Rest}})
    end.

%%% Decoding

%% The graph's edges, the syndrome, the correction and the cuts are written out as lists; the proof that a packing of odd cuts bounds
%% every correction's weight is priv/lean/decoding.lean, the same text in every certificate
decoding(Graph, Fired, Correction) -> decoding(Graph, Fired, Correction, #{}).
decoding(#{detectors := N, edges := Es} = Graph, Fired, #{edges := Is, weight := W, cuts := Cuts} = Correction, Opts) ->
    case pq_matching:check(Graph, Fired, Correction) of
        ok ->
            {ok, Theory} = file:read_file(filename:join(code:priv_dir(pq), "lean/decoding.lean")), Int = fun integer_to_list/1,
            Edge = fun({U, V, We, _}) -> ["(", Int(U), ", ", Int(V), ", ", Int(We), ")"] end, List = fun(F, L) -> ["[", lists:join(", ", [F(X) || X <- L]), "]"] end,
            Src = [Theory, "\n/-! ## The instance: ", Int(N), " detectors, the boundary is ", Int(N), " -/\n\n",
                   "def graph : List Edge :=\n  ", List(Edge, tuple_to_list(Es)), "\n",
                   "def fired : List ℕ := ", List(Int, Fired), "\n",
                   "def correction : List Edge := ", List(fun(I) -> Edge(element(I + 1, Es)) end, Is), "\n",
                   "def cuts : List (ℕ × List ℕ) :=\n  ", List(fun({Y, S}) -> ["(", Int(Y), ", ", List(Int, S), ")"] end, Cuts), "\n\n",
                   "set_option maxRecDepth 100000 in\n/-- the correction explains the syndrome with weight ", Int(W), ", and none is lighter -/\n",
                   "theorem decoding :\n    Corrects ", Int(N), " fired correction ∧ (∀ e ∈ correction, e ∈ graph) ∧ weight correction = ", Int(W), " ∧\n",
                   "    ∀ J : List Edge, (∀ e ∈ J, e ∈ graph) → Corrects ", Int(N), " fired J → ", Int(W), " ≤ weight J := by\n",
                   "  refine ⟨by decide +kernel, by decide +kernel, by decide +kernel, fun J hG hJ => ?_⟩\n",
                   "  have b := bound ", Int(N), " fired graph cuts (by decide +kernel) J hG hJ\n",
                   "  have s : (cuts.map fun c => c.1).sum = 2 * ", Int(W), " := by decide +kernel\n  omega\n\nend PqcfDecoding\n"],
            check(unicode:characters_to_binary(Src), Opts);
        Err -> Err
    end.

%%% Polynomials in s and j: #{{Ds, Dj} => Rational}

%% an amplitude U + V s with U = u_re + u_im j, V = v_re + v_im j
amp_poly({{q, Ure, Uim}, {q, Vre, Vim}}) ->
    pclean(#{{0, 0} => Ure, {0, 1} => Uim, {1, 0} => Vre, {1, 1} => Vim}).

%% an element of Q[sqrt 2] as {rational, rational}: r0 + r1 s
real_poly({R0, R1}) -> pclean(#{{0, 0} => R0, {1, 0} => R1}).

padd(A, B) -> pclean(maps:fold(fun(K, V, Acc) -> maps:update_with(K, fun(X) -> pq_sym_exact:radd(X, V) end, V, Acc) end, A, B)).
psub(A, B) -> padd(A, maps:map(fun(_, V) -> pq_sym_exact:rneg(V) end, B)).

pmul(A, B) ->
    pclean(maps:fold(fun({Da, Ja}, Va, Acc) ->
                             maps:fold(fun({Db, Jb}, Vb, Inner) ->
                                               K = {Da + Db, Ja + Jb},
                                               P = pq_sym_exact:rmul(Va, Vb),
                                               maps:update_with(K, fun(X) -> pq_sym_exact:radd(X, P) end, P, Inner)
                                       end, Acc, B)
                     end, #{}, A)).

pclean(P) -> maps:filter(fun(_, {0, _}) -> false; (_, _) -> true end, P).

%% reduce modulo s^2 - 2 and j^2 + 1, collecting the cofactors
reduce(P) -> reduce(P, #{}, #{}).

reduce(P, Q1, Q2) ->
    case [K || {Ds, Dj} = K <- maps:keys(P), Ds >= 2 orelse Dj >= 2] of
        [] -> {Q1, Q2, P};
        [{Ds, Dj} = K | _] when Ds >= 2 ->
            C = maps:get(K, P),
            Term = #{{Ds - 2, Dj} => C},
            reduce(psub(P, pmul(Term, #{{2, 0} => {1, 1}, {0, 0} => {-2, 1}})), padd(Q1, Term), Q2);
        [{Ds, Dj} = K | _] ->
            C = maps:get(K, P),
            Term = #{{Ds, Dj - 2} => C},
            reduce(psub(P, pmul(Term, #{{0, 2} => {1, 1}, {0, 0} => {1, 1}})), Q1, padd(Q2, Term))
    end.

%% a polynomial as a canonical expression in the symbols s and j
expr(P) when map_size(P) =:= 0 -> 0;
expr(P) ->
    {add, [{mul, [num(C), mono(Ds, {sym, s}), mono(Dj, {sym, j})]} || {{Ds, Dj}, C} <- lists:sort(maps:to_list(P))]}.

mono(0, _) -> 1;
mono(1, X) -> X;
mono(K, X) -> {pow, X, K}.

rat_of({rat, N, D}) -> pq_sym_exact:rat(N, D);
rat_of(N) when is_integer(N) -> pq_sym_exact:rat(N, 1).

num({N, 1}) -> N;
num(N) when is_integer(N) -> N;
num({N, D}) -> {rat, N, D};
num({rat, _, _} = Q) -> Q.

%% polynomial identities L = R as one theorem: by reflection (PqcfCert, in lean-check's base environment: the
%% canonical forms compared by the kernel) when every coefficient is an integer, else over ℚ with Tactic (ring).
%% Opts: method => reflect | tactic (default reflect where possible). Reflection scales to thousands of terms; ring
%% does not (a 575-term gcd certificate ran for over 30 minutes).
identities(Name, Pairs, Tactic, Opts) ->
    Exprs = lists:append([[L, R] || {L, R} <- Pairs]),
    case maps:get(method, Opts, reflect) =:= reflect andalso lists:all(fun integral/1, Exprs) of
        true -> reflect(Name, Pairs);
        false -> theorem(Name, vars(Exprs), [eq(L, R) || {L, R} <- Pairs], Tactic)
    end.

integral({rat, _, _}) -> false;
integral(T) when is_tuple(T) -> lists:all(fun integral/1, tuple_to_list(T));
integral(L) when is_list(L) -> lists:all(fun integral/1, L);
integral(_) -> true.

%% theorem Name : forall rho : N -> Q, eval rho L1 = eval rho R1 /\ .. := fun rho => <cert .., ..>
%%
%% maxRecDepth is raised with the size of the statement: the kernel evaluates PqcfCert.eval by recursion, and the
%% default 512 stops a few hundred terms in (a 256-term enumeration at d = 9 failed on it while d = 7 passed).
%% lean-check allows this option and maxHeartbeats, and nothing else.
reflect(Name, Pairs) ->
    Vars = vars(lists:append([[L, R] || {L, R} <- Pairs])),
    Index = maps:from_list(lists:zip(Vars, lists:seq(0, length(Vars) - 1))),
    Legend = ["-- variables: ", lists:join(", ", [["v ", integer_to_list(I), " = ", ident(V)] || {V, I} <- lists:zip(Vars, lists:seq(0, length(Vars) - 1))]), "\n"],
    Eqs = [["PqcfCert.eval ρ (", cert_term(L, Index), ") = PqcfCert.eval ρ (", cert_term(R, Index), ")"] || {L, R} <- Pairs],
    Proofs = [["PqcfCert.cert _ _ (by decide +kernel) ρ"] || _ <- Pairs],
    Proof = case Proofs of [P] -> P; _ -> ["⟨", lists:join(", ", Proofs), "⟩"] end,
    Depth = rec_depth(Pairs),
    unicode:characters_to_binary(["set_option maxHeartbeats 0 in\nset_option maxRecDepth ", integer_to_list(Depth),
                                  " in\n", Legend, "theorem ", Name, " : ∀ ρ : ℕ → ℚ,\n    ",
                                  lists:join(" ∧\n    ", Eqs), " :=\n  fun ρ => ", Proof, "\n"]).

%% 512 (Lean's default) or 16 times the number of nodes, whichever is larger
rec_depth(Pairs) -> max(512, 16 * lists:sum([term_nodes(L) + term_nodes(R) || {L, R} <- Pairs])).

term_nodes({add, Ts}) -> 1 + lists:sum([term_nodes(T) || T <- Ts]);
term_nodes({mul, Ts}) -> 1 + lists:sum([term_nodes(T) || T <- Ts]);
term_nodes({pow, X, _}) -> 1 + term_nodes(X);
term_nodes(_) -> 1.

%% an expression as a PqcfCert.E term (sums and products as balanced trees: depth log n, within the parser's limits)
cert_term(N, _) when is_integer(N), N >= 0 -> [".c ", integer_to_list(N)];
cert_term(N, _) when is_integer(N) -> [".c (", integer_to_list(N), ")"];
cert_term({sym, X}, Index) -> [".v ", integer_to_list(maps:get(X, Index))];
cert_term({add, []}, _) -> ".c 0";
cert_term({mul, []}, _) -> ".c 1";
cert_term({add, Ts}, Index) -> tree(".add", Ts, Index);
cert_term({mul, Ts}, Index) -> tree(".mul", Ts, Index);
cert_term({pow, X, K}, Index) when is_integer(K), K >= 0 -> [".pow (", cert_term(X, Index), ") ", integer_to_list(K)];
cert_term(X, _) -> error({pq_lean, {not_a_polynomial, X}}).

tree(_, [T], Index) -> cert_term(T, Index);
tree(Op, Ts, Index) ->
    {A, B} = lists:split(length(Ts) div 2, Ts),
    [Op, " (", tree(Op, A, Index), ") (", tree(Op, B, Index), ")"].

%%% Lean source

%% theorem Name (x y : ℚ) : Eq1 ∧ Eq2 := by Tactic. Lean's elaboration budget (maxHeartbeats, 200000 by default) is
%% lifted: large certificates exceed it while building the statement, and lean-check bounds the wall time anyway.
%% maxRecDepth is raised with the statement for the same reason as in reflect/2: a conjunction of a few hundred
%% equations is that deep, and the default 512 stops the elaborator in the middle of it (Grover's 43-gate run, 344
%% equations, failed on it).
%% Several equations are one conjunction, which `ring` cannot prove on its own (norm_num can, and the callers that
%% split their own goals say so in the tactic): the goals are split first, the anonymous constructor flattening the
%% right-nested ∧.
theorem(Name, Vars, Eqs, Tactic0) ->
    Tactic = case length(Eqs) > 1 andalso iolist_to_binary([Tactic0]) =:= <<"ring">> of
                 true -> ["refine ⟨", lists:join(", ", ["?_" || _ <- Eqs]), "⟩ <;> ring"];
                 false -> Tactic0
             end,
    Binders = case Vars of
                  [] -> <<>>;
                  _ -> [" (", lists:join(" ", [ident(V) || V <- Vars]), " : ℚ)"]
              end,
    Stmt = lists:join(" ∧ ", Eqs),
    Body = unicode:characters_to_binary(["theorem ", Name, Binders, " :\n    ", Stmt, " := by\n  ", Tactic, "\n"]),
    Depth = max(512, 2 * byte_size(Body)),
    <<"set_option maxHeartbeats 0 in\nset_option maxRecDepth ", (integer_to_binary(Depth))/binary, " in\n",
      Body/binary>>.

eq(L, R) -> ["(", to_lean(L), " : ℚ) = ", to_lean(R)].

%% a polynomial expression with exact rational coefficients as Lean source over ℚ (character data: Unicode code points)
to_lean(N) when is_integer(N), N >= 0 -> integer_to_list(N);
to_lean(N) when is_integer(N) -> ["(", integer_to_list(N), ")"];
to_lean({rat, N, D}) -> ["((", integer_to_list(N), " : ℚ) / ", integer_to_list(D), ")"];
to_lean({sym, X}) -> ident(X);
to_lean({add, []}) -> "0";
to_lean({mul, []}) -> "1";
to_lean({add, L}) -> ["(", lists:join(" + ", [to_lean(T) || T <- L]), ")"];
to_lean({mul, L}) -> ["(", lists:join(" * ", [to_lean(T) || T <- L]), ")"];
to_lean({pow, X, K}) when is_integer(K), K >= 0 -> ["(", to_lean(X), " ^ ", integer_to_list(K), ")"];
to_lean(X) -> error({pq_lean, {not_a_polynomial, X}}).

%% a symbol as a Lean identifier: plain when it is one, else in «»
ident(X) when is_atom(X) -> ident(atom_to_binary(X));
ident(X) ->
    case re:run(X, <<"^[A-Za-z_][A-Za-z0-9_]*$">>) =/= nomatch andalso not lists:member(X, keywords()) of
        true -> X;
        false -> ["«", X, "»"]
    end.

keywords() -> [<<"theorem">>, <<"lemma">>, <<"def">>, <<"fun">>, <<"by">>, <<"have">>, <<"show">>, <<"from">>, <<"at">>,
               <<"if">>, <<"then">>, <<"else">>, <<"do">>, <<"let">>, <<"in">>, <<"end">>, <<"with">>, <<"match">>,
               <<"open">>, <<"namespace">>, <<"section">>, <<"variable">>, <<"universe">>, <<"where">>, <<"calc">>,
               <<"import">>, <<"instance">>, <<"structure">>, <<"class">>, <<"axiom">>, <<"example">>].

vars(Es) -> lists:usort(lists:append([syms(E) || E <- Es])).
syms({sym, X}) -> [X];
syms(T) when is_tuple(T) -> lists:append([syms(X) || X <- tuple_to_list(T)]);
syms(L) when is_list(L) -> lists:append([syms(X) || X <- L]);
syms(_) -> [].

%%% Checking

%% the source and, when a checker is available, lean-check's verdict
check(Src, Opts) ->
    Checker = maps:get(checker, Opts, default),
    Timeout = maps:get(timeout, Opts, 300000),
    case checker(Checker) of
        none -> {ok, #{source => Src}};
        % lean_check through a variable: PQCF does not depend on it, and xref must not look for it
        local -> M = lean_check, {ok, #{source => Src, verdict => M:check(Src, #{timeout => Timeout})}};
        {node, N} -> {ok, #{source => Src, verdict => erpc:call(N, lean_check, check, [Src, #{timeout => Timeout}],
                                                                Timeout + 10000)}}
    end.

checker(default) ->
    case code:ensure_loaded(lean_check) of
        {module, _} -> local;
        _ -> none
    end;
checker(C) -> C.
