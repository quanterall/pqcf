#!/usr/bin/env escript
%%! +S 6
%% Z production by longitudinally polarized protons at 500 GeV with electroweak corrections, against the figures of https://arxiv.org/abs/2211.03561 and
%% https://arxiv.org/abs/2212.05292.
%% escript comparison/sanc/sanc_polarized.escript UNPOLARIZED_GRID POLARIZED_GRID [lowest | correction [POINTS]]
main([Pdf, Pol]) -> main([Pdf, Pol, "lowest"]), main([Pdf, Pol, "correction"]);
main([Pdf, Pol, "correction"]) -> main([Pdf, Pol, "correction", "1500000"]);
main([Pdf, Pol, Part | R]) ->
    ok = io:setopts([{encoding, unicode}]), Dir = filename:dirname(filename:absname(escript:script_name())), true = code:add_patha(filename:join(Dir, "../../_build/default/lib/pq/ebin")),
    {ok, M, B} = compile:file(filename:join(Dir, "sanc_polarized_published.erl"), [binary]), {module, M} = code:load_binary(M, "published", B),
    O = (input())#{pdf => Pdf, polarized => Pol}, case {Part, R} of {"lowest", []} -> lowest(O); {"correction", [N]} -> correction(O#{points => list_to_integer(N)}) end.

%% masses of the papers; the scheme and the scale of the densities are found in the part lowest
input() -> #{gf => 1.1663787e-5, alpha0 => 1 / 137.035999084, mw => 80.379, mz => 91.1876, gz => 2.4952, mh => 125.25, mt => 172.76, mb => 4.78, mc => 1.67, ms => 0.15, mu => 0.066, md => 0.066, me => 0.51099895e-3,
             mmu => 0.1056583745, mtau => 1.77686, ml => 0.1056583745, scale => 91.1876, pt => {25.0, 25.0}, eta => {2.5, 2.5}, mass => 50.0, energy => 500.0, bins => [30, 50, 50]}.
%% {name in the figures, our histogram, width of a bin}: the names of the leptons are exchanged there
variables() -> [{y, rapidity, 0.1}, {plus, minus, 0.1}, {minus, plus, 0.1}].
label(y) -> "rapidity"; label(plus) -> "eta, called mu+"; label(minus) -> "eta, called mu−".
c(Q, V, L) -> sanc_polarized_published:curve(Q, V, L).
no_weak() -> Z = lists:duplicate(4, lists:duplicate(4, [0.0, 0.0])), {[3.0, 5.0, 7.0, 9.0], Z, Z}.
p(F, A) -> io:format(F, A).
s(X, N) -> [case X < 0 of true -> "−"; false -> "" end, float_to_list(abs(X) + 0.0, [{decimals, N}])].

lowest(O) ->
    F = pq_dy_zpol:densities(O), Run = fun(X) -> pq_dy_zpol:run(maps:merge(O#{tables => no_weak(), densities => F, points => 200000}, X)) end,
    p("## Lowest order~n~n### Cross sections in pb~n~nThe helicities of the protons are those of the figures, opposite to ours.~n~n| scheme | scale | without polarization | ++ | +− | −− |~n| --- | --- | --- | --- | --- | --- |~n", []),
    Row = fun(N, Mu, #{none := #{born := {B, E}}, first := #{born := {Fi, _}}, both := #{born := {D, _}}}) ->
              p("| ~ts | ~ts | ~.4f ± ~.4f | ~ts |~n", [N, Mu, B, E, lists:join(" | ", [s(V, 4) || V <- [B - 2 * Fi + D, B - D, B + 2 * Fi + D]])]) end,
    R = Run(#{scheme => gmu}), Row("Gμ", "M_Z", R), Row("α(0)", "M_Z", Run(#{scheme => alpha})), Row("Gμ", "mass of the pair", Run(#{scheme => gmu, scale => pair, densities => pq_dy_zpol:densities(O#{scale => pair})})),
    % corrected curve over 1 + delta
    Total = fun(V, L) -> 0.1 * lists:sum([X / (1 + D / 100) || {X, D} <- lists:zip(c(sigma, V, L), c(delta, V, L))]) end,
    [p("| figures, ~ts | | ~.4f | ~ts |~n", [label(V), Total(V, {0, 0}), lists:join(" | ", [s(Total(V, L), 4) || L <- [{1, 1}, {1, -1}, {-1, -1}]])]) || {V, _, _} <- variables()],
    p("~n### Curves~n~nMean and root of the mean square of the differences, weighted with the cross section; the sign of our A_L is reversed.~n~n", []),
    p("| variable | A_L, figure minus PQCF | rms | A_LL, figure minus PQCF | rms | rms of A_L with the leptons' names of the figures |~n| --- | --- | --- | --- | --- | --- |~n", []),
    #{none := No} = R, A = pq_dy_zpol:asymmetries(R),
    Column = fun(H, J) -> [element(1, element(J, X)) || X <- maps:get(H, A)] end, W = fun(H) -> [B || {_, {B, _}, _} <- maps:get(H, No)] end,
    [begin
         {M1, R1} = means([X + Y || {X, Y} <- lists:zip(c(al, V, lo), Column(H, 2))], W(H)), {M2, R2} = means([X - Y || {X, Y} <- lists:zip(c(all, V, lo), Column(H, 5))], W(H)),
         {_, R3} = means([X + Y || {X, Y} <- lists:zip(c(al, V, lo), Column(V1, 2))], W(H)), p("| ~ts | ~ts | ~ts | ~ts | ~ts | ~ts |~n", [label(V), s(M1, 5), s(R1, 5), s(M2, 5), s(R2, 5), s(R3, 5)])
     end || {V, H, _} <- variables(), V1 <- [case V of y -> rapidity; _ -> V end]],
    p("~n### Asymmetries over the rapidity~n~n| rapidity | A_L, PQCF, sign reversed | A_L, figure | A_LL, PQCF | A_LL, figure |~n| --- | --- | --- | --- | --- |~n", []),
    [p("| ~ts | ~ts | ~ts | ~ts | ~ts |~n", [s(Y, 2), s(-A1, 4), s(F1, 4), s(A2, 4), s(F2, 4)])
     || {J, {Y, {A1, _}, _, _, {A2, _}, _, _}, {F1, F2}} <- lists:zip3(lists:seq(0, 29), maps:get(rapidity, A), lists:zip(c(al, y, lo), c(all, y, lo))), J rem 3 =:= 0], p("~n", []).

%% the quantities of the figures from the samples, sums over the bins with positions From .. From + N - 1; Q: delta | al | all | dal; L: helicities
correction(O) ->
    T = pq_dy_zpol:tables(O), Run = fun(X) -> pq_dy_zpol:run(maps:merge(O#{scheme => gmu, tables => T}, X)) end, R1 = Run(#{flip => false, loops => gmu}), R0 = Run(#{flip => false}), R2 = Run(#{}),
    p("## Correction~n~n### Totals~n~n| coupling of the correction | kernel for polarized quarks | σ, per cent | Δσ_L, per cent | Δσ_LL, per cent |~n| --- | --- | --- | --- | --- |~n", []),
    [p("| ~ts | ~s | ~ts ± ~ts | ~ts ± ~ts | ~ts ± ~ts |~n", [N, K | lists:append([[s(100 * D, 3), s(100 * E, 3)] || X <- [none, first, both], #{X := #{delta := {D, E}}} <- [R]])])
     || {N, K, R} <- [{"α(0)", "as printed", R0}, {"Gμ", "as printed", R1}, {"α(0)", "with the flip of the helicity", R2}]],
    Fig = fun(V) -> S = c(sigma, V, {0, 0}), 100 * (lists:sum(S) / lists:sum([X / (1 + D / 100) || {X, D} <- lists:zip(S, c(delta, V, {0, 0}))]) - 1) end, p("| figures | | ~ts | | |~n", [s(Fig(y), 3)]),
    p("~n### All curves~n~nFigure minus PQCF, weighted with the cross section: mean, and root of the mean square. δ in percentage points, asymmetries in units of 0.001. The column error is our mean statistical error.~n~n", []),
    p("| curve | variable | mean, α(0) | rms, α(0) | mean, Gμ | rms, Gμ | error |~n| --- | --- | --- | --- | --- | --- | --- |~n", []),
    [begin
         {Fc, U} = figure(Q, V, L), Wt = c(sigma, V, {0, 0}), [P0, P1] = [ours(Q, H, L, R) || R <- [R0, R1]], [{M0, D0}, {M1, D1}] = [means([U * X - U * Y || {X, {Y, _}} <- lists:zip(Fc, P)], Wt) || P <- [P0, P1]],
         p("| ~ts | ~ts | ~ts | ~ts | ~ts | ~ts | ~ts |~n", [name(Q, L), label(V), s(M0, 3), s(D0, 3), s(M1, 3), s(D1, 3), s(U * lists:sum([E || {_, E} <- P0]) / length(P0), 3)])
     end || {Q, L} <- [{delta, {A, B}} || {A, B} <- [{0, 0}, {1, 1}, {1, -1}, {-1, 1}, {-1, -1}]] ++ [{al, no}, {all, no}], {V, H, _} <- variables()],
    [begin
         p("~n### ~ts~n~n| ~ts | PQCF | error | figure |~n| --- | --- | --- | --- |~n", [Title, Var]), {Fc, _} = figure(Q, V, L), P = ours(Q, H, L, R0), N = length(Fc),
         [p("| ~ts | ~ts | ~ts | ~ts |~n", [s(X0 + 0.1 * (J - 0.5), 2), s(A, De), s(E, De), s(B, De)]) || X0 <- [-0.05 * N], {J, {A, E}, B} <- lists:zip3(lists:seq(1, N), P, Fc), J rem St =:= 1]
     end || {Q, V, H, L, De, St, Title, Var} <- [{delta, y, rapidity, {0, 0}, 2, 3, "δ without polarization over the rapidity, per cent", "rapidity"}, {delta, plus, minus, {0, 0}, 2, 5, "δ without polarization over the pseudorapidity called μ+, per cent", "eta"},
                                                 {delta, minus, plus, {0, 0}, 2, 5, "δ without polarization over the pseudorapidity called μ−, per cent", "eta"},
                                                 {dal, y, rapidity, no, 2, 2, "δA_L over the rapidity, per cent, arXiv:2212.05292", "rapidity"}, {dal, plus, minus, no, 2, 5, "δA_L over the pseudorapidity called μ+, per cent, arXiv:2212.05292", "eta"},
                                                 {dal, minus, plus, no, 2, 5, "δA_L over the pseudorapidity called μ−, per cent, arXiv:2212.05292", "eta"}]].

name(delta, {A, B}) -> ["δ(", [case X of 1 -> "+"; -1 -> "−"; 0 -> "0" end || X <- [A, B]], ")"];
name(al, _) -> "A_L, corrected minus lowest";
name(all, _) -> "A_LL, corrected minus lowest".
figure(delta, V, L) -> {c(delta, V, L), 1};
figure(dal, V, _) -> {c(dal, V, nlo), 1};
figure(Q, V, _) -> {[B - A || {A, B} <- lists:zip(c(Q, V, lo), c(Q, V, nlo))], 1000}.

%% [{value, error}] over the bins. The figures' helicities are opposite to ours in A_L
ours(Q, H, L, #{samples := Rs}) ->
    {From, N} = case H of rapidity -> {2, 30}; plus -> {32, 50}; minus -> {82, 50} end,
    Of = fun([No, Fi, Bo]) -> [X, Y, Z] = [lists:sublist(K, From, N) || K <- [No, Fi, Bo]], [value(Q, L, A) || A <- lists:zip(lists:zip3(X, Y, Z), lists:reverse(Y))] end,
    [pq_top_gluon:stat(K) || K <- transpose([Of(R) || R <- Rs])].
value(delta, {A, B}, {{N, F, D}, G}) -> [X0, X1] = [element(J, N) - A * element(J, F) - B * element(J, G) + A * B * element(J, D) || J <- [1, 2]], 100 * (X1 / X0 - 1);
value(al, _, {{{N0, N1}, {F0, F1}, _}, _}) -> F0 / N0 - F1 / N1;
value(all, _, {{{N0, N1}, _, {B0, B1}}, _}) -> B1 / N1 - B0 / N0;
value(dal, _, {{{N0, N1}, {F0, F1}, _}, _}) -> 100 * (F1 / N1 / (F0 / N0) - 1).

means(D, W) -> S = lists:sum(W), {lists:sum([X * V || {X, V} <- lists:zip(D, W)]) / S, math:sqrt(lists:sum([X * X * V || {X, V} <- lists:zip(D, W)]) / S)}.
transpose([[] | _]) -> [];
transpose(L) -> [[hd(X) || X <- L] | transpose([tl(X) || X <- L])].
