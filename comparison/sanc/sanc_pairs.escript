#!/usr/bin/env escript
%% Additional lepton pairs in Z -> l- l+, against the figures of https://arxiv.org/abs/1706.05571 (PHOTOS, SANC, KORALW).
%% Usage, from the root of the repository: escript comparison/sanc/sanc_pairs.escript GRID [spectrum|soft|decay [POINTS]]
%% GRID is the central member of NNPDF2.3 NLO (NNPDF23_nlo_as_0119_0000.dat), which is not in the repository.
-define(ME, 0.51099895e-3).
-define(MM, 0.1056583745).

main([Pdf | Rest]) ->
    io:setopts([{encoding, unicode}]), true = code:add_patha("_build/default/lib/pq/ebin"), Dir = filename:dirname(escript:script_name()),
    {ok, Mod, Bin} = compile:file(filename:join(Dir, "sanc_pairs_published"), [binary]), {module, Mod} = code:load_binary(Mod, "", Bin),
    {Part, N} = case Rest of [] -> {all, 200000}; [P] -> {list_to_atom(P), 200000}; [P, K] -> {list_to_atom(P), list_to_integer(K)} end,
    F = pq_pair_emission:spectrum(#{pdf => Pdf}), [run(X, F, N) || X <- [spectrum, soft, decay], Part =:= all orelse Part =:= X], ok.

m(e) -> ?ME;
m(mu) -> ?MM.
n(e) -> "e";
n(mu) -> "μ".

%% the corrections to the mass spectrum
run(spectrum, F, N) ->
    Ms = [52.5, 55.5, 60.5, 65.5, 70.5, 75.5, 80.5, 85.5, 88.5, 90.5, 92.5, 95.5, 100.5, 110.5], Pub = sanc_pairs_published:delta(), Own = sanc_pairs_published:own(),
    All = [begin
               O = #{ml => m(A), mf => m(B)}, {Weight, Total} = exact(O, N),
               [New, Old, Exact, Sanc] = [pq_top_weak:spread(fun(W) -> 100 * G(W) end, [W || {W, _} <- column({A, B, photos}, Pub)])
                                          || G <- [fun(W) -> pq_pair_emission:correction(W, F, O) end, fun(W) -> pq_pair_emission:correction(W, F, O#{kind => initial}) end,
                                                   fun(W) -> pq_pair_emission:correction(W, F, O#{weight => Weight, total => Total}) end, fun(W) -> pq_pair_emission:leading(W, F, O) end]],
               Grid = [W || {W, _} <- column({A, B, photos}, Pub)], {A, B, [{K, lists:zip(Grid, V)} || {K, V} <- [{final, New}, {initial, Old}, {exact, Exact}, {sanc, Sanc}]]}
           end || {A, B} <- [{e, e}, {e, mu}, {mu, e}, {mu, mu}]],
    [begin
         out("~n## Pairs ~ts⁻~ts⁺ in Z → ~ts⁻~ts⁺, δ in %~n~n| M, GeV | final state | PHOTOS | initial state | leading logarithms | SANC | exact matrix element |~n|---|---|---|---|---|---|---|~n", [n(B), n(B), n(A), n(A)]),
         [out("| ~.1f | ~.3f | ~ts | ~.3f | ~.3f | ~ts | ~.3f |~n", [W, at(W, final, T), pub(W, {A, B, photos}, Pub), at(W, initial, T), at(W, sanc, T), pub(W, {A, B, sanc}, Pub), at(W, exact, T)]) || W <- Ms]
     end || {A, B, T} <- All],
    out("~n## Differences over all bins of the figures, 50 to 120 GeV~n~n| emitting | emitted | ours | published | bins | mean difference | mean absolute difference | sum of ours / published, 50 to 88 GeV |~n|---|---|---|---|---|---|---|---|~n"),
    [line(A, B, Name, column(K, T), What, P) || {A, B, T} <- All, {K, Name, What, P} <- [{final, "final state", "PHOTOS", column({A, B, photos}, Pub)}, {exact, "exact matrix element", "PHOTOS", column({A, B, photos}, Pub)}, {sanc, "leading logarithms", "SANC", column({A, B, sanc}, Pub)}]
         ++ [{X, atom_to_list(X) ++ " state", "own points", V} || B =:= e, {{A1, X}, V} <- Own, A1 =:= A]];
%% pairs below 1 GeV; the figure draws every bin one width too low, as those of the decay do, so a value belongs to the next interval
run(soft, F, _) ->
    [begin
         out("~n## Pairs ~ts⁻~ts⁺ below 1 GeV of energy in Z → ~ts⁻~ts⁺, δ in 10⁻³ %~n~n| M, GeV | ours | PHOTOS |~n|---|---|---|~n", [n(L), n(L), n(L), n(L)]), O = #{ml => m(L), mf => m(L), energy => 1.0},
         [begin
              % mean over the bin, weighted with the spectrum
              Ws = [A + (B - A) * (J + 0.5) / 8 || J <- lists:seq(0, 7)], V = lists:sum([W * F(W) * pq_pair_emission:correction(W, F, O) || W <- Ws]) / lists:sum([W * F(W) || W <- Ws]),
              out("| ~.1f–~.1f | ~.2f | ~.2f |~n", [A, B, 1.0e5 * V, 1.0e3 * P])
          end || {{_, _, P}, {A, B, _}} <- lists:zip(lists:droplast(H), tl(H)), A > 60.0]
     end || {L, H} <- sanc_pairs_published:soft()];
%% spectra of the exact decay with 10^6 events
run(decay, _, N) ->
    D = fun(O) -> pq_pair_emission:decay(O#{points => N, bins => 1000}) end, E = #{ml => ?ME, mf => ?MM}, R = #{ml => ?MM, mf => ?ME}, U = #{ml => ?MM, mf => ?MM},
    [#{probability := {Pe, Ee}, spectra := Se}, #{probability := {Pu, Eu}, spectra := Su}, #{probability := {F1, _}, spectra := S1}, #{probability := {F2, _}, spectra := S2}, #{probability := {F3, E3}, spectra := S3}, #{probability := {X1, D1}}, #{probability := {X2, D2}}, #{probability := {X3, D3}}, #{probability := {X4, D4}}] =
        [D(O) || O <- [E, U#{matrix => equal}, E#{matrix => {factor, 0}}, R#{matrix => {factor, 0}}, U#{matrix => {factor, 0}}, E#{matrix => first}, R#{matrix => first}, U#{matrix => first}, #{ml => ?ME, mf => ?ME, matrix => first}]],
    out("~n## Probability relative to Z → l⁻l⁺, in %~n~n| final state | matrix element | probability |~n|---|---|---|~n"),
    [out("| ~ts | ~ts | ~.5f ± ~.5f |~n", [A, B, 100 * P, 100 * Er]) || {A, B, P, Er} <- [{"e⁻e⁺μ⁻μ⁺", "exact", Pe, Ee}, {"μ⁻μ⁺μ⁻μ⁺", "exact", Pu, Eu}, {"μ⁻μ⁺μ⁻μ⁺", "factorized, one source", F3, E3},
        {"e⁻e⁺μ⁻μ⁺", "exact, electrons radiate", X1, D1}, {"e⁻e⁺μ⁻μ⁺", "exact, muons radiate", X2, D2}, {"μ⁻μ⁺μ⁻μ⁺", "exact, one source", X3, D3}, {"e⁻e⁺e⁻e⁺", "exact, one source", X4, D4}]],
    % the sum of the two sources, as PHOTOS has it; the names are those of the electrons first
    Two = fun(A, B) -> [(X + Y) / (F1 + F2) || {X, Y} <- lists:zip(maps:get(A, S1), maps:get(B, S2))] end, Mean = [(X + Y) / 2 / F3 || {X, Y} <- lists:zip(maps:get(llf, S3), maps:get(lff, S3))],
    Ours = #{ee => {maps:get(ll, Se), Pe, Two(ll, ff)}, mumu => {maps:get(ff, Se), Pe, Two(ff, ll)}, mumue => {maps:get(lff, Se), Pe, Two(lff, llf)}, muee => {maps:get(llf, Se), Pe, Two(llf, lff)}, mumumu => {maps:get(llf, Su), Pu, Mean}, mupmup => {maps:get(lf_same, Su), Pu, [X / F3 || X <- maps:get(lf_same, S3)]}},
    Pub = sanc_pairs_published:spectra(), Names = [{ee, "e⁻e⁺ in e⁻e⁺μ⁻μ⁺"}, {mumu, "μ⁻μ⁺ in e⁻e⁺μ⁻μ⁺"}, {mumue, "μ⁻μ⁺e in e⁻e⁺μ⁻μ⁺"}, {muee, "μe⁻e⁺ in e⁻e⁺μ⁻μ⁺"}, {mumumu, "μ⁻μ⁺μ in μ⁻μ⁺μ⁻μ⁺"}, {mupmup, "μ⁺μ⁺ in μ⁻μ⁺μ⁻μ⁺"}],
    Edges = [0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0],
    [begin
         {H, P, Fa} = maps:get(K, Ours), [Kw, Ph] = [column({K, X}, Pub) || X <- [koralw, photos]],
         out("~n## Mass² of ~ts over M², events of 10⁶~n~n| from | to | exact | KORALW | ratio | factorized | PHOTOS | ratio |~n|---|---|---|---|---|---|---|---|~n", [T]),
         [begin
              % whole bins of the figures, 1 / 110.09 wide
              [I0, I1] = [min(110, round(X * 110.09)) || X <- [A, B]], [X, Y] = [1.0e6 * part(G, I0 / 110.09, min(1.0, I1 / 110.09 + if I1 =:= 110 -> 0.01; true -> 0.0 end)) || G <- [[V / P || V <- H], Fa]],
              [Q, W] = [lists:sum(lists:sublist(G ++ lists:duplicate(20, 0), I0 + 1, if I1 =:= 110 -> 20; true -> I1 - I0 end)) || G <- [Kw, Ph]],
              out("| ~.3f | ~.3f | ~w | ~w | ~.3f | ~w | ~w | ~.3f |~n", [I0 / 110.09, min(1.0, I1 / 110.09), round(X), Q, X / max(1, Q), round(Y), W, Y / max(1, W)])
          end || {A, B} <- lists:zip(lists:droplast(Edges), tl(Edges))]
     end || {K, T} <- Names].

%% ratio of the exact and the factorized form with one source by Q / S for Z at rest, and the exact probability by the logarithm of the mass
exact(#{ml := Ml, mf := Mf} = O, N) ->
    Bins = 40, [H, G] = [begin #{spectra := #{ll := X}} = pq_pair_emission:decay(O#{matrix => M, bins => Bins, points => N}), X end || M <- [first, {factor, 0}]],
    R = list_to_tuple([X / Y || {X, Y} <- lists:zip(H, G), Y > 0.0]), Z = tuple_size(R), W = fun(X) -> T = max(1.0, min(Z * 1.0, X * Bins + 0.5)), I = min(Z - 1, trunc(T)), element(I, R) + (T - I) * (element(I + 1, R) - element(I, R)) end,
    Ps = pq_top_weak:spread(fun(M) -> #{probability := {P, _}} = pq_pair_emission:decay(O#{mz => M, matrix => first, points => N div 8}), {M, P / pq_pair_emission:probability(M, #{ml => Ml, mf => Mf})} end, [50.0, 85.0, 120.0]),
    [{A, X}, {B, Y}, {_, V}] = Ps, {W, fun(M) -> pq_pair_emission:probability(M, O) * if M < B -> X + (M - A) / (B - A) * (Y - X); true -> Y + (M - B) / 35 * (V - Y) end end}.

column(K, L) -> {K, V} = lists:keyfind(K, 1, L), V.
at(W, K, T) -> {_, V} = lists:keyfind(W, 1, column(K, T)), V.
pub(W, K, Pub) -> case lists:keyfind(W, 1, column(K, Pub)) of {_, V} -> io_lib:format("~.3f", [V]); false -> "–" end.

line(A, B, Name, T, What, P) ->
    D = [{W, X, Y} || {W, Y} <- P, {W1, X} <- T, W1 == W], N = length(D), Low = [{X, Y} || {W, X, Y} <- D, W < 88.0],
    out("| ~ts⁻~ts⁺ | ~ts⁻~ts⁺ | ~ts | ~ts | ~w | ~.4f | ~.4f | ~.3f |~n", [n(A), n(A), n(B), n(B), Name, What, N, lists:sum([X - Y || {_, X, Y} <- D]) / N, lists:sum([abs(X - Y) || {_, X, Y} <- D]) / N, lists:sum([X || {X, _} <- Low]) / lists:sum([Y || {_, Y} <- Low])]).

%% of a histogram with 1000 bins from 0 to 1
part(H, A, B) -> lists:sum([V * max(0.0, min(B, (J + 1) / 1000) - max(A, J / 1000)) * 1000 || {J, V} <- lists:enumerate(0, H)]).

out(F) -> out(F, []).
out(F, A) -> io:put_chars(string:replace(io_lib:format(F, A), " -", " −", all)).
