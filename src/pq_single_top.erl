%% Production of single top quarks with the complete one-loop electroweak correction, https://arxiv.org/abs/1008.1859: process
%%   s: u antid -> t antib;  bu: b u -> t d;  bd: b antid -> t antiu.
%% The scattering is the decay t -> b u antid of pq_top_weak with lines crossed: the diagrams of pq_cc_oneloop at the W's virtuality S and
%% U = (pt - pu)^2, with S = s > 0 in the s channel and S < 0, U < 0 or U = s in the others. alpha(0) scheme.
%%
%% correction/1: diagrams and photons below an energy cut, over the angle; harder photons in Rust (native/pq_nif/src/topline.rs); both in the
%% limit of small masses of b, u and d, all equal to one regulating mass. collinear/2 then changes the masses of the incoming quarks to
%% the given ones, or subtracts their logarithms in the MS-bar scheme:
%%   delta(m) - delta(m0) = alpha / (2 pi) Q^2 log(m0^2 / m^2) int dz [(1 + z^2) / (1 - z)]_+ sigma(z s) / sigma(s),
%%   delta(MS-bar) = delta(m) - alpha / (2 pi) Q^2 int dz [(1 + z^2) / (1 - z) (log(mu^2 / m^2) - 1 - 2 log(1 - z))]_+ sigma(z s) / sigma(s).
%% Logarithms of the outgoing quarks' masses cancel. Powers of the b quark's mass over the energy are left out of the correction, not of born/1.
%%
%% width_shift/1: a width G of the top quark in the place of the photon's mass, z / (z + i mt G) in the top quark's propagator next to a
%% photon, z = 2 pt.k. What it adds to the correction has a limit for G -> 0, given by soft photons alone.
%%
%% Internally the W's mass is the unit, and corrections are in units of alpha / (4 pi).
-module(pq_single_top).
-export([correction/1, born/1, lowest/2, virtual/1, hard/1, photons/1, collinear/2, width_shift/1, width_effect/1, decay_width_effect/1, soft/3, angles/1, input/1]).

-define(PI, 3.141592653589793).
-define(LA, {1, 100000000000000}).
-define(GEV2_PB, 3.8937937e8).
-type process() :: s | bu | bd.
-type estimate() :: {float(), float()}.
-export_type([process/0]).

%% rs: energy in GeV; mb, mu, md: the quarks' masses; mass: the regulating mass over the W's; cut: photon energy over rs / 2 (the paper's
%% omega); nodes: angles for the diagrams without and with a heavy boson in the box; mu_f: scale of the MS-bar subtraction
input(O) ->
    D = #{process => s, rs => 200.0, alpha => 1 / 137.035999, mw => 80.403, mz => 91.1876, mh => 120.0, gw => 2.141, mt => 174.2, mb => 4.7, mu => 0.062, md => 0.083,
          mass => {1, 1000}, cut => 1.0e-5, nodes => 8, points => 1000000, copies => 8, seed => 1},
    #{mw := W, mt := Mt, rs := Rs, mb := Mb, mu := Mu, md := Md} = M = maps:merge(D, O),
    M#{t => Mt * Mt / W / W, s => Rs * Rs / W / W, mu_f => maps:get(mu_f, M, W),
       ew => pq_ew:model(maps:merge(#{ms => 0.215, mc => 1.5, me => 0.51099892e-3, mmu => 0.105658369, mtau => 1.77699}, maps:merge(maps:with([ms, mc, me, mmu, mtau], M), #{mb => Mb, mu => Mu, md => Md, mw => W, mz => maps:get(mz, M), mh => maps:get(mh, M), mt => Mt})))}.

unit(#{alpha := A}) -> A / (4 * ?PI).

%% born: the lowest order in pb with the b quark's mass. delta, msbar: the correction in parts of the lowest order, with the masses of the incoming
%% quarks and with their logarithms subtracted; width: what the top quark's width adds; error: that of the photon loop
-spec correction(map()) -> #{born := float(), virtual := float(), hard := float(), delta := float(), msbar := float(), width := float(), error := float()}.
correction(O) ->
    I = input(O), V = virtual(O), {H, E} = hard(O), U = unit(I),
    #{born => born(O), virtual => V, hard => H, delta => U * (V + H + collinear(masses, O)), msbar => U * (V + H + collinear(msbar, O)), width => U * width_shift(O), error => U * E}.

%% the lowest order in pb, with the b quark's mass
-spec born(map()) -> float().
born(O) ->
    #{process := P, rs := Rs, alpha := A, mw := W, mz := Z, gw := G, mt := Mt, mb := Mb} = input(O), Par = #{rs => Rs, alpha => A, mw => W, mz => Z, gw => G, mt => Mt, mb => Mb},
    case P of s -> pq_top_gluon:born_cross(Par); _ -> pq_top_gluon:born_exchange(Par#{process => P}) end.

%% and for a massless b quark, up to a constant, at s in units of the W's mass^2
-spec lowest(float(), map()) -> float().
lowest(S, #{t := T}) when S =< T -> 0.0;
lowest(S, #{t := T, process := s, gw := G, mw := W}) -> X = G / W, (S - T) * (2 * S - T - T * T / S) / S / ((S - 1) * (S - 1) + X * X);
lowest(S, #{t := T, process := bu}) -> X = S - T, X * X / (S * (1 + X));
lowest(S, #{t := T, process := bd}) -> A = S + 1, B = S - T + 1, (A * (B - 1) - (A + B) * math:log(B) + B - 1) / (S * S).

%% S and U of the diagrams at t = (p1 - p3)^2, for the momenta p1 + p2 -> p3 (top) + p4, and the lowest order's weight without 1 / |S - 1|^2
kinematics(#{process := s, s := S, t := T}, X) -> {S, X, (S + X) * (S + X - T)};
kinematics(#{process := bu, s := S, t := T}, X) -> {X, T - S - X, S * (S - T)};
kinematics(#{process := bd, s := S, t := T}, X) -> {X, S, (S + X) * (S + X - T)}.

%% [{t, weight}] over t from - (S - T) to 0, weights with sum 1: evenly in t or in 1 / (1 - t), denser at both ends, where logarithms are
angles(#{s := S, t := T, process := P, nodes := N} = I) ->
    X = S - T, Ys = [{Y * Y * (3 - 2 * Y), 6 * Y * (1 - Y) * W} || {Y, W} <- gauss(N)],
    L = [case P of s -> {-X * Y, W}; _ -> V = 1 - Y * X / (1 + X), {1 - 1 / V, W} end || {Y, W} <- Ys], Ws = [W * element(3, kinematics(I, Z)) || {Z, W} <- L], Sum = lists:sum(Ws),
    [{Z, W / Sum} || {{Z, _}, W} <- lists:zip(L, Ws)].

%% all diagrams and the photons below the cut
-spec virtual(map()) -> float().
virtual(O) ->
    #{process := Pr, t := T, s := S0, ew := Ew, mass := {A, B}, cut := Cut} = I = input(O), M2 = {A * A, B * B}, D = #{t => exact(T), qu => 2 / 3, qd => -1 / 3, la => ?LA, mb => M2, ml => M2, model => Ew},
    % the parts one after the other in processes of their own; what depends on S alone once in the s channel
    Jobs = [{common, S0} || Pr =:= s] ++ [{K, X} || {X, _} <- angles(I), K <- [photon, z | [vertices || Pr =/= s]]],
    R = maps:from_list(lists:zip(Jobs, spread(fun({common, S}) -> element(2, pq_cc_oneloop:by_virtuality(exact(S), D, off_shell));
                                                 ({K, X}) -> {S, U, _} = kinematics(I, X),
                                                             element(2, case K of vertices -> pq_cc_oneloop:by_virtuality(exact(S), D, {angle, U}); photon -> pq_cc_oneloop:photon_boxes(exact(S), exact(U), D); z -> pq_cc_oneloop:z_boxes(exact(S), exact(U), D) end)
                                              end, Jobs))),
    lists:sum([W * (maps:get({common, S0}, R, 0.0) + maps:get({vertices, X}, R, 0.0) + maps:get({photon, X}, R) + maps:get({z, X}, R) + soft(I, X, Cut * math:sqrt(S0) / 2)) || {X, W} <- angles(I)]).

%% {charge with the sign of its current, energy in the centre of mass, mass^2, direction}, the top quark third; twice the scalar products
particles(#{process := P, s := S, t := T, mass := {A, B}}, X) ->
    Q = case P of s -> [-2 / 3, -1 / 3, 2 / 3, 1 / 3]; bu -> [1 / 3, -2 / 3, 2 / 3, -1 / 3]; bd -> [1 / 3, -1 / 3, 2 / 3, -2 / 3] end, W = math:sqrt(S), M = A * A / B / B, Y = T - S - X,
    {lists:zip3(Q, [W / 2, W / 2, (S + T) / 2 / W, (S - T) / 2 / W], [M, M, T, M]), #{{1, 2} => S, {3, 4} => S - T, {1, 3} => T - X, {2, 4} => -X, {1, 4} => -Y, {2, 3} => T - Y}}.

soft(I, X, E) -> {Ps, Ds} = particles(I, X), pq_top_weak:soft({Ps, halves(Ds)}, E).

%%% Hard photons

%% photons above the cut in units of alpha / (4 pi) of the lowest order, for small masses
-spec hard(map()) -> estimate().
hard(O) ->
    #{cut := Cut, rs := Rs, mass := {A, B}, mw := W} = I = input(O), M = A / B * W, {X, E} = photons(I#{mb => M, mu => M, md => M, e_min => Cut * Rs / 2}), K = unit(I) * born(I#{mb => 1.0e-3}), {X / K, E / K}.

%% the cross section in pb with a photon of more than e_min GeV in the centre of mass, with all masses, and gt: the top quark's width
-spec photons(map()) -> estimate().
photons(O) ->
    #{process := Pr, rs := Rs, mt := Mt, mb := Mb, mu := Mu, md := Md, alpha := Al, mw := W, mz := Z, gw := Gw, e_min := E, points := N, copies := Cp, seed := Seed} = I = input(O),
    G2 = 4 * ?PI * Al / (1 - W * W / Z / Z), Kind = case Pr of s -> 1; bu -> 2; bd -> 3 end, Self = self(),
    Par = [float(X) || X <- [Rs, Mt, Mb, Mu, Md, maps:get(gt, I, 0.0), W, Gw, G2 * G2 / 4 * 4 * ?PI * Al, E, 2 / 3, -1 / 3, 2 / 3, -1 / 3]],
    Pids = [{J, spawn_link(fun() -> _ = rand:seed(exsss, {Seed, J, 7919}), U = [rand:uniform() || _ <- [1, 2, 3, 4, 5]], Self ! {self(), (loop({Kind, Heavy}, Par, U, N, 0.0) - case I of #{difference := true} -> loop({Kind, Heavy}, lists:sublist(Par, 5) ++ [0.0 | lists:nthtail(6, Par)], U, N, 0.0); _ -> 0.0 end) / N} end)} || J <- lists:seq(1, Cp), Heavy <- [true, false]],
    R = [{J, receive {P, X} -> X end} || {J, P} <- Pids], pq_top_gluon:stat([lists:sum([X || {K, X} <- R, K =:= J]) || J <- lists:seq(1, Cp)]).
loop(_, _, _, 0, S) -> S;
loop(Kind, Par, U, N, S) -> K = min(N, 1000000), {ok, {X, U1}} = pq_nif:top_photon_sum(Kind, Par, U, K), loop(Kind, Par, U1, N - K, S + X).

%%% Logarithms of the incoming quarks' masses

%% what the correction for the regulating mass needs for the quarks' masses, or for the subtraction at the scale mu_f, in units of alpha / (4 pi)
-spec collinear(masses | msbar, map()) -> float().
collinear(What, O) ->
    #{process := P, mass := {A, B}, mw := W, mu_f := Mu, mb := Mb, mu := Mup, md := Md, s := S} = I = input(O), L0 = 2 * math:log(A / B), {P0, P1} = splitting(I, S),
    lists:sum([2 * Q * Q * case What of
                               masses -> (L0 - 2 * math:log(M / W)) * P0;
                               msbar -> -(2 * math:log(Mu / W) - L0 - 1) * P0 + 2 * P1
                           end || {Q, M} <- case P of s -> [{2 / 3, Mup}, {1 / 3, Md}]; bu -> [{1 / 3, Mb}, {2 / 3, Mup}]; bd -> [{1 / 3, Mb}, {1 / 3, Md}] end]).

%% int_0^1 dz [(1 + z^2) / (1 - z) (1, log(1 - z))]_+ sigma(z s) / sigma(s): in log(1 - z) down to z = 1/2 or the threshold, in log(z - zm) below
splitting(#{t := T} = I, S) ->
    B = lowest(S, I), Zm = T / S, Zc = max(0.5, (1 + Zm) / 2), H = math:log(1 - Zm), F = fun(Z) -> (1 + Z * Z) * lowest(Z * S, I) / B - 2 end,
    One = fun(G) ->
                  lists:sum([2 * W * F(1 - math:exp(X)) * G(X) || J <- lists:seq(0, 17), {Y, W} <- gauss(16), X <- [math:log(1 - Zc) - 2 * (J + Y)]])
                  + lists:sum([W * D / (1 - Zm - D) * F(Zm + D) * G(math:log(1 - Zm - D)) || J <- lists:seq(0, 19), {Y, W} <- gauss(16), D <- [(Zc - Zm) * math:exp(-(J + Y))]])
          end,
    % above z = zm the subtracted - 2 / (1 - z), and the plus distribution's own integral of (1 + z^2 - 2) / (1 - z) = - (1 + z)
    {One(fun(_) -> 1.0 end) + 2 * H + 1.5, One(fun(X) -> X end) + H * H - 1.75}.

%%% The top quark's width

%% the limit G -> 0 in units of alpha / (4 pi): soft photons only
-spec width_shift(map()) -> float().
width_shift(O) -> I = input(O), lists:sum([W * begin {Top, Others} = legs(particles(I, X)), shift(Top, Others) end || {X, W} <- angles(I#{nodes => 16})]).

%% for the width gt in GeV and the quarks' own masses, in the kinematics too: the diagrams' infrared divergent parts, no soft photons from the top quark, and the
%% difference of two photon loops with the same points
-spec width_effect(map()) -> estimate().
width_effect(O) ->
    #{gt := G, mw := W, rs := Rs, cut := Cut} = I = input(maps:merge(#{gt => 1.54688}, O)), E = Cut * Rs / 2 / W,
    V = lists:sum([Wx * begin {Ps, Ds} = L = massive(I, X), {Top, Others} = legs(L), diagrams_width(Top, Others, G / W) + soft_without(3, Ps, halves(Ds), E) end || {X, Wx} <- angles(I#{nodes => 16})]),
    K = unit(I) * born(I), {H, Dh} = photons(I#{e_min => Cut * Rs / 2, difference => true}), {V + H / K, Dh / K}.

%% particles/2 with the quarks' masses, at the angle that belongs to t = X without them
massive(#{process := P, s := S, t := T, mw := W, mb := Mb, mu := Mu, md := Md} = I, X) ->
    {Ps, _} = particles(I, X), R = math:sqrt(S), [B, U, D] = [M * M / W / W || M <- [Mb, Mu, Md]], Ms = [M1, M2, M3, M4] = case P of s -> [U, D, T, B]; bu -> [B, U, T, D]; bd -> [B, D, T, U] end,
    En = fun(A, C) -> (S + A - C) / 2 / R end, Es = [En(M1, M2), En(M2, M1), En(M3, M4), En(M4, M3)], Mom = fun(E, M) -> math:sqrt(max(0.0, E * E - M)) end, C = 1 + 2 * X / (S - T),
    [Z1, Z2, Z3, Z4] = [Sg * Mom(E, M) || {Sg, E, M} <- lists:zip3([1, -1, 1, -1], Es, Ms)], Cos = fun(A, Bx) when A =< 2, Bx > 2 -> C; (_, _) -> 1 end, Zs = {Z1, Z2, Z3, Z4}, Et = list_to_tuple(Es),
    {[{Q, E, M} || {{Q, _, _}, E, M} <- lists:zip3(Ps, Es, Ms)], maps:from_list([{{A, Bx}, 2 * (element(A, Et) * element(Bx, Et) - element(A, Zs) * element(Bx, Zs) * Cos(A, Bx))} || {A, Bx} <- [{1, 2}, {3, 4}, {1, 3}, {2, 4}, {1, 4}, {2, 3}]])}.

halves(Ds) -> [{A, B, D / 2} || {{A, B}, D} <- maps:to_list(Ds)].
legs({Ps, Ds}) -> {lists:nth(3, Ps), [{lists:nth(J, Ps), maps:get({min(J, 3), max(J, 3)}, Ds) / 2, Side} || {J, Side} <- [{1, other}, {2, other}, {4, same}]]}.

%% the same for t -> b f f' with the W on its shell in the diagrams, cut: the photon energy over the W's mass in the top quark's rest frame
-spec decay_width_effect(map()) -> estimate().
decay_width_effect(O) ->
    #{gt := G, mw := W, mt := Mt, mz := Z, gw := Gw, alpha := Al, mb := Mb, cut := Cut, points := N, copies := Cp, seed := Seed} = I = input(maps:merge(#{gt => 1.54688}, O)), Pair = maps:get(pair, O, leptons),
    {M1, M2} = case Pair of leptons -> {1.0e-3, maps:get(ml, O, 0.105658369)}; quarks -> {maps:get(mu, I), maps:get(md, I)} end,
    J = #{t := T, qu := Qu, qd := Qd, colours := Nc} = pq_top_weak:input(#{pair => Pair, alpha => Al, mw => W, mz => Z, mt => Mt}), B = Mb * Mb / W / W, R = math:sqrt(T),
    Legs = fun(Y) ->
                   {[P1, {Q2, _, _}, {Q3, E3, _}, {Q4, E4, _}], Ds} = pq_top_weak:four(1.0, Y * (T - 1), T, J), D2 = (T + B - 1) / 2,
                   {[P1, {Q2, D2 / R, B}, {Q3, E3, M1 * M1 / W / W}, {Q4, E4, M2 * M2 / W / W}], [case X of {1, 2, _} -> {1, 2, D2}; _ -> X end || X <- Ds]}
           end,
    L = [{Wy * (1 - Y) * (1 + Y * (T - 1)), Y} || {Y, Wy} <- gauss(12)],
    V = lists:sum([Wy * begin {Ps, Ds} = Legs(Y), diagrams_width(hd(Ps), [{lists:nth(K, Ps), D, other} || {1, K, D} <- Ds], G / W) + soft_without(1, Ps, Ds, Cut) end || {Wy, Y} <- L]) / lists:sum([Wy || {Wy, _} <- L]),
    G2 = 4 * ?PI * Al / (1 - W * W / Z / Z), Par = fun(Gt) -> [0.0, Mt, Mb, M1, M2, Gt, W, Gw, G2 * G2 / 4 * Nc * 4 * ?PI * Al, Cut * W, 2 / 3, -1 / 3, float(Qu), float(Qd)] end, Self = self(),
    Born = pq_top_gluon:born(#{mw => W, mz => Z, mt => Mt, gw => Gw, alpha => Al, colours => Nc, mb => Mb, m1 => M1, m2 => M2}),
    Pids = [spawn_link(fun() -> _ = rand:seed(exsss, {Seed, K, 7919}), U = [rand:uniform() || _ <- [1, 2, 3, 4, 5]], Self ! {self(), lists:sum([loop({0, H}, Par(G), U, N, 0.0) - loop({0, H}, Par(0.0), U, N, 0.0) || H <- [true, false]]) / N} end) || K <- lists:seq(1, Cp)],
    {H, Dh} = pq_top_gluon:stat([receive {P, X} -> X end || P <- Pids]), K = unit(I) * Born, {V + H / K, Dh / K}.

%% minus the soft photons that involve particle J
soft_without(J, Ps, Ds, E) -> pq_top_weak:soft({[case K of J -> setelement(1, P, 0); _ -> P end || {K, P} <- lists:enumerate(Ps)], Ds}, E) - pq_top_weak:soft({Ps, Ds}, E).


%% top quark {charge with sign, energy, mass^2} and the other charged particles with p.pt and whether they are on the same side of the reaction.
%% Photons with the top quark's current times z / (z + i mt G) minus the same without a width, real and virtual ones; G and the cut drop out.
%% Real ones in the top quark's rest frame: int dOmega / (2 pi) pt.p / (pt.n p.n) log(2 w n.pt / (mt G))
-spec shift({float(), float(), float()}, [{{float(), float(), float()}, float(), same | other}]) -> float().
shift({C, _, T} = Top, Others) ->
    M = math:sqrt(T), E = 1.0e-6, G = 1.0e-6, {N, Dn} = ?LA, La = N / Dn, Soft = fun pq_top_weak:soft/2,
    Pair = fun({Q, _, M2}, D) ->
                   En = D / M, A = {1, M, T}, B = {1, En, M2}, Cut = (Soft({[A], []}, E) + Soft({[B], []}, E) - Soft({[A, B], [{1, 2, D}]}, E)) / 4,
                   -4 * C * Q * (math:log(4 * En * En / M2) * math:log(2 * E / G) - Cut)
           end,
    diagrams_width(Top, Others, G) - 2 * C * C * (2 * math:log(2 * E / G) - math:log(4 * E * E / La) + 2) + lists:sum([Pair(P, D) || {P, D, _} <- Others]).

%% the diagrams' part: with P^2 = (x pt +- (1 - x) p)^2, log(P^2 / la) -> 2 log(1 + P^2 / (- i x mt G)) in int dx pt.p / P^2, and
%% log(mt^2 / la) -> 2 log(mt / G) in the top quark's field
-spec diagrams_width({float(), float(), float()}, [{{float(), float(), float()}, float(), same | other}], float()) -> float().
diagrams_width({C, _, T}, Others, G) ->
    M = math:sqrt(T), {N, Dn} = ?LA, La = math:log(N / Dn),
    Pair = fun({Q, _, M2}, D, Side) ->
                   % the path in x keeps Im P^2 < 0 where P^2 has zeros
                   Tv = (M2 + D) / (T + M2 + 2 * D), Sg = case Side of same -> -1; other -> 1 end,
                   4 * C * Q * lists:sum([begin
                                              {Y, Dy} = case Side of same -> {X * (1 - X) * (Tv - X) / Tv, ((1 - 2 * X) * (Tv - X) - X * (1 - X)) / Tv}; other -> {0.0, 0.0} end,
                                              U = {X, Y}, V = {1 - X, -Y}, P2 = add(add(times(T, mul(U, U)), times(M2, mul(V, V))), times(2 * Sg * D, mul(U, V))),
                                              L = add(add(times(2, ln(add({1.0, 0.0}, mul({0.0, 1 / (M * G)}, mul(P2, inv(U)))))), times(-1, ln(P2))), {La, 0.0}),
                                              Wx * element(1, mul(mul({Sg * D, 0.0}, {1.0, Dy}), mul(inv(P2), L)))
                                          end || {X, Wx} <- pq_top_gluon:nodes_u()])
           end,
    2 * C * C * (2 * math:log(M / G) - math:log(T) + La) + lists:sum([Pair(P, D, Side) || {P, D, Side} <- Others]).

ln({A, B}) -> {math:log(A * A + B * B) / 2, math:atan2(B, A)}.
add({A, B}, {C, D}) -> {A + C, B + D}.
times(K, {A, B}) -> {K * A, K * B}.
mul({A, B}, {C, D}) -> {A * C - B * D, A * D + B * C}.
inv({A, B}) -> N = A * A + B * B, {A / N, -B / N}.
spread(F, L) -> pq_top_weak:spread(F, L).
gauss(N) -> [{(1 + X) / 2, W / 2} || {X, W} <- pq_top_gluon:legendre(N)].
exact(X) -> pq_top_weak:exact(X).
