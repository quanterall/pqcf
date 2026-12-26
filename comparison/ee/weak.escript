#!/usr/bin/env escript
%% The weak corrections to e- e+ -> gamma gamma of arXiv:2211.11467 recomputed with pq_ee_weak, |cos theta| < 0.9; seconds.
%%   rebar3 compile && escript comparison/ee/weak.escript
main(_) ->
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    [begin
         #{z := {Zl, Zr}, w := W} = pq_ee_weak:parts(E, #{}),
         io:format("~p GeV: Z ~.3f (e- left) ~.3f (e- right), W ~.3f (left only)~n", [E, Zl, Zr, W]),
         [io:format("  ~p: ~.3f %~n", [Pol, pq_ee_weak:delta(gamma_gamma, E, Pol)]) || Pol <- [{0, 0}, {0.8, 0.3}, {-0.8, 0.3}]]
     end || E <- [250, 500, 1000]].
