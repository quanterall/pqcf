#!/usr/bin/env escript
%% Which lepton is which in pq_dy_z: distribution of |pseudorapidity| of l+ from the event loop against the lowest order integrated here from
%% q antiq -> l- l+ with (1 + c)^2 for equal and (1 - c)^2 for opposite helicities, c: cosine between the quark and l-. LHC, 8 TeV, mass above 110 GeV.
%%   rebar3 compile && escript comparison/sanc/lepton_names.escript CT14nlo_0000.dat
main([D]) ->
 [code:add_patha(X) || X <- filelib:wildcard("_build/default/lib/*/ebin")],
 Mw = 80.379, Mz = 91.1876, Gz = 2.4952, E = 8000.0, C = #{pdf => D, gf => 1.1663787e-5, alpha0 => 1 / 137.035999084, mw => Mw, mz => Mz, gz => Gz, energy => E, pt => {25.0, 25.0}, eta => {2.5, 2.5}, mass => 110.0, points => 300000, bins => [1, 1, 5, 1], lepton => {0.0, 2.5}},
 No = [[[0.0 || _ <- lists:seq(1, 8)] || _ <- lists:seq(1, 4)] || _ <- [u, d]], F = pq_dy_gq:tables((maps:merge(pq_dy_z:parameters(#{}), C))#{boson => z, photons => false, scale => 150.0, alpha => 1 / 137.036}),
 #{lepton := H} = pq_dy_z:run(C#{scale => 150.0, tables => {[3.0, 5.0, 7.0, 9.0], No, No}, densities => F, ml => 0.1056583745}),
 T = lists:sum([B || {_, {B, _}, _} <- H]), io:format("share of |pseudorapidity| 0-0.5, 0.5-1, 1-1.5, 1.5-2, 2-2.5~npq_dy_z, l+  :"), [io:format(" ~.4f", [B / T]) || {_, {B, _}, _} <- H], io:format("~n"),
 S = pq_pdf:load(D), Sw = 1 - Mw * Mw / Mz / Mz, G = fun(Q, I) -> K = math:sqrt(Sw * (1 - Sw)), {(I - Sw * Q) / K, -Sw * Q / K} end, {Ll, Lr} = G(-1, -0.5), Ns = 48, Nc = 200,
 Lo = 110.0, Bin = fun(X, V, Tu) -> A = abs(X), case A < 2.5 of true -> I = trunc(A / 0.5) + 1, setelement(I, Tu, element(I, Tu) + V); false -> Tu end end,
 Ms = [{Lo * math:exp(U), 1} || J <- lists:seq(0, 39), U <- [math:log(4000 / Lo) * math:pow((J + 0.5) / 40, 2)]], Z5 = {0.0, 0.0, 0.0, 0.0, 0.0},
 {P, N} = lists:foldl(fun({J, M}, Acc0) ->
   Sh = M * M, De = (Sh - Mz * Mz) * (Sh - Mz * Mz) + Mz * Mz * Gz * Gz, Wm = 2 * (J + 0.5) / 40, Ym = math:log(E / M),
   A = fun(Q, X, Y) -> R = -Q / Sh + X * Y * (Sh - Mz * Mz) / De, I = X * Y * Mz * Gz / De, R * R + I * I end,
   Cu = [{Id, {A(Q, Gl, Ll) + A(Q, Gr, Lr), A(Q, Gl, Lr) + A(Q, Gr, Ll)}} || {Id, Q, I3} <- [{2, 2 / 3, 0.5}, {4, 2 / 3, 0.5}, {1, -1 / 3, -0.5}, {3, -1 / 3, -0.5}, {5, -1 / 3, -0.5}], {Gl, Gr} <- [G(Q, I3)]],
   lists:foldl(fun(K, Acc1) -> Y = Ym * (2 * (K + 0.5) / Ns - 1), X1 = M / E * math:exp(Y), X2 = M / E * math:exp(-Y),
     L = [{Ea, Op, pq_pdf:xf(Id, X1, 150.0, S) * pq_pdf:xf(-Id, X2, 150.0, S), pq_pdf:xf(-Id, X1, 150.0, S) * pq_pdf:xf(Id, X2, 150.0, S)} || {Id, {Ea, Op}} <- Cu],
     E1 = lists:sum([Ea * F1 || {Ea, _, F1, _} <- L]), O1 = lists:sum([Op * F1 || {_, Op, F1, _} <- L]), E2 = lists:sum([Ea * F2 || {Ea, _, _, F2} <- L]), O2 = lists:sum([Op * F2 || {_, Op, _, F2} <- L]),
     lists:foldl(fun(I, {Pp, Nn}) -> Co = 2 * (I + 0.5) / Nc - 1, Pt = M / 2 * math:sqrt(1 - Co * Co), Em = Y + math:atanh(Co), Ep = Y - math:atanh(Co),
        case Pt > 25 andalso abs(Em) < 2.5 andalso abs(Ep) < 2.5 of true ->
          %% Co: cosine of l- to the first proton; the quark comes from the first (E1, O1) or the second proton
          V = Wm * Ym * Sh * (E1 * (1 + Co) * (1 + Co) + O1 * (1 - Co) * (1 - Co) + E2 * (1 - Co) * (1 - Co) + O2 * (1 + Co) * (1 + Co)), {Bin(Ep, V, Pp), Bin(Em, V, Nn)};
                                                                                            false -> {Pp, Nn} end end, Acc1, lists:seq(0, Nc - 1)) end, Acc0, lists:seq(0, Ns - 1)) end, {Z5, Z5}, lists:enumerate(0, [M || {M, _} <- Ms])),
 [begin X = lists:sum(tuple_to_list(R)), io:format("integral, ~s  :", [Na]), [io:format(" ~.4f", [V / X]) || V <- tuple_to_list(R)], io:format("~n") end || {Na, R} <- [{"l+", P}, {"l-", N}]].
