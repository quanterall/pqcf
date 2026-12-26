#!/usr/bin/env escript
%% The weak corrections to e- e+ -> gamma gamma of arXiv:2211.11467, gamma Z of arXiv:2111.11490 and Z Z of arXiv:2401.13402 with
%% pq_ee_weak, |cos theta| < 0.9; seconds.
%%   rebar3 compile && escript comparison/ee/weak.escript
main(_) ->
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    [begin
         #{z := {Zl, Zr}, w := W} = pq_ee_weak:parts(E, #{}),
         io:format("~p GeV: Z ~.3f (e- left) ~.3f (e- right), W ~.3f (left only)~n", [E, Zl, Zr, W]),
         [io:format("  ~p: ~.3f %~n", [Pol, pq_ee_weak:delta(gamma_gamma, E, Pol)]) || Pol <- [{0, 0}, {0.8, 0.3}, {-0.8, 0.3}]]
     end || E <- [250, 500, 1000]],
    Opts = #{parameters => #{alpha => 1 / 137.03599976, mw => 80.451495, mz => 91.1876, mh => 125.0}},
    [begin
         io:format("gamma Z, ~p GeV (G_mu scheme, no polarisation: ~.3f %)~n", [E, pq_ee_weak:delta(gamma_z, E, {0, 0}, Opts#{scheme => gmu})]),
         [io:format("  ~p: ~.3f %~n", [Pol, pq_ee_weak:delta(gamma_z, E, Pol, Opts)])
          || Pol <- [{0, 0}, {1, -1}, {-1, 1}, {-0.8, 0.3}, {0.8, -0.3}, {-0.8, 0}, {0.8, 0}]]
     end || E <- [250, 500, 1000]],
    Zz = #{parameters => #{mt => 172.76, mtau => 1.77686}},
    [begin
         io:format("Z Z, ~p GeV (G_mu scheme, no polarisation: ~.3f %)~n", [E, pq_ee_weak:delta(z_z, E, {0, 0}, Zz#{scheme => gmu})]),
         [io:format("  ~p: ~.3f %~n", [Pol, pq_ee_weak:delta(z_z, E, Pol, Zz)])
          || Pol <- [{0, 0}, {1, -1}, {-1, 1}, {-0.8, 0.3}, {0.8, -0.3}, {-0.8, 0}, {0.8, 0}]]
     end || E <- [250, 500, 1000]].
