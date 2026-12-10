%% Writes the trace-identity certificates (examples/lean/certificates/so32_traces.lean, e8_traces.lean) from the root
%% systems, as reflective identities checked by PqcfCert.cert2 (lean-check >= 0.4.0). Run from the repository root:
%%   erlc -o /tmp examples/lean/generators/traces.erl && erl -noshell -pa _build/default/lib/*/ebin -pa /tmp \
%%     -eval 'traces:write("examples/lean/certificates"), halt().'
%% The roots are written in the orthogonal basis of the Cartan subalgebra (pq_liealg checks the same identities in
%% the Dynkin basis; the bases differ by an invertible linear map).
-module(traces).
-export([write/1]).

write(Dir) ->
    ok = file:write_file(filename:join(Dir, "so32_traces.lean"), unicode:characters_to_binary(so32())),
    ok = file:write_file(filename:join(Dir, "e8_traces.lean"), unicode:characters_to_binary(e8())).

x(I) -> {sym, list_to_atom("x" ++ integer_to_list(I))}.
lin(Terms) -> {add, [{mul, [C, x(I)]} || {I, C} <- Terms]}.
psum(Ws, K) -> {add, [{pow, lin(W), K} || W <- Ws]}.
index(N) -> maps:from_list([{list_to_atom("x" ++ integer_to_list(I)), I - 1} || I <- lists:seq(1, N)]).

thm(Name, Doc, L, R, Ix) ->
    T = fun(E) -> pq_lean:cert_term(E, Ix) end,
    ["/-- ", Doc, " -/\ntheorem ", Name, " (ρ : ℕ → ℚ) : PqcfCert.eval ρ (", T(L), ") = PqcfCert.eval ρ (", T(R),
     ") :=\n  PqcfCert.cert2 _ _ (by decide +kernel) ρ\n\n"].

so32() ->
    N = 16, Ix = index(N),
    Roots = [[{I, Si}, {J, Sj}] || I <- lists:seq(1, N), J <- lists:seq(I + 1, N), Si <- [1, -1], Sj <- [1, -1]],
    Vec = [[{I, S}] || I <- lists:seq(1, N), S <- [1, -1]],
    ["/-!\n# SO(32): adjoint traces in vector traces (PQCF pq_liealg, plan BR3; certification L8)\n\n",
     "Orthogonal basis x_1 .. x_16 of the Cartan subalgebra: the adjoint's nonzero weights ±x_i ± x_j (480; the 16 zero\n",
     "weights add nothing), the vector's ±x_i (32). Tr F^k = Σ (μ·x)^k. Written by examples/lean/generators/traces.erl.\n-/\n\n",
     "set_option maxHeartbeats 0\n\nnamespace PqcfSO32\n\n",
     thm("trace2", "Tr F² = 30 tr F²", psum(Roots, 2), {mul, [30, psum(Vec, 2)]}, Ix),
     thm("trace4", "Tr F⁴ = 24 tr F⁴ + 3 (tr F²)²", psum(Roots, 4),
         {add, [{mul, [24, psum(Vec, 4)]}, {mul, [3, psum(Vec, 2), psum(Vec, 2)]}]}, Ix),
     thm("trace6", "Tr F⁶ = 15 tr F² tr F⁴ (no tr F⁶ term: its factor n − 32 vanishes for SO(32))", psum(Roots, 6),
         {mul, [15, psum(Vec, 2), psum(Vec, 4)]}, Ix),
     "end PqcfSO32\n"].

e8() ->
    N = 8, Ix = index(N),
    D8 = [[{I, 2 * Si}, {J, 2 * Sj}] || I <- lists:seq(1, N), J <- lists:seq(I + 1, N), Si <- [1, -1], Sj <- [1, -1]],
    Sp = [lists:enumerate(S) || S <- signs(N), length([1 || -1 <- S]) rem 2 =:= 0],
    Roots = D8 ++ Sp,
    240 = length(Roots),
    ["/-!\n# E8: no independent quartic or sextic Casimir (PQCF pq_liealg, plan BR3; certification L8)\n\n",
     "The 240 roots of E8 in the orthogonal basis x_1 .. x_8, scaled by 2 to keep integers: 2(±x_i ± x_j) (112) and\n",
     "Σ ±x_i with an even number of minus signs (128). P_k = Σ_roots (α·x)^k (the 8 zero weights add nothing); the\n",
     "identities are unchanged by the scaling (both sides homogeneous of the same degree). Written by\n",
     "examples/lean/generators/traces.erl.\n-/\n\n",
     "set_option maxHeartbeats 0\n\nnamespace PqcfE8\n\n",
     thm("trace4", "Tr F⁴ = (Tr F²)² / 100", {mul, [100, psum(Roots, 4)]}, {mul, [psum(Roots, 2), psum(Roots, 2)]}, Ix),
     thm("trace6", "Tr F⁶ = (Tr F²)³ / 7200", {mul, [7200, psum(Roots, 6)]},
         {mul, [psum(Roots, 2), psum(Roots, 2), psum(Roots, 2)]}, Ix),
     "end PqcfE8\n"].

signs(0) -> [[]];
signs(N) -> [[S | R] || S <- [1, -1], R <- signs(N - 1)].
