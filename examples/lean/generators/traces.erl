%% Writes the SO(32) trace-identity certificate (examples/lean/certificates/so32_traces.lean) from the root system, as
%% reflective identities checked by PqcfCert.cert2 (lean-check >= 0.4.0). (e8_traces.lean is written by hand: its 128
%% dense roots, expanded one by one as here, exceed the kernel's memory; it factors their sum by the binomial theorem.)
%% Run from the repository root:
%%   erlc -o /tmp examples/lean/generators/traces.erl && erl -noshell -pa _build/default/lib/*/ebin -pa /tmp \
%%     -eval 'traces:write("examples/lean/certificates"), halt().'
%% The roots are written in the orthogonal basis of the Cartan subalgebra (pq_liealg checks the same identities in
%% the Dynkin basis; the bases differ by an invertible linear map).
-module(traces).
-export([write/1]).

write(Dir) ->
    ok = file:write_file(filename:join(Dir, "so32_traces.lean"), unicode:characters_to_binary(so32())).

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

