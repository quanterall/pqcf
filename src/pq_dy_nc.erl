%% The neutral-current Drell-Yan process q antiq -> gamma, Z -> l- l+ of free quarks with the complete one-loop electroweak correction,
%% https://arxiv.org/abs/0711.0625: the MS-bar logarithms of the quarks' mass subtracted, a least mass of the lepton pair, fixed width of the Z.
%%
%% correction/1 has four parts: photons of the quarks, photons of the leptons (both in closed form: soft and virtual, and an integral over z = s'/s),
%% the interference of the two, and the weak part.
%%   The interference: boxes with a photon and a photon or Z (pq_cc_oneloop:pair_box/4), soft photons, and hard ones with the spectrum
%%   - 12 Qq Ql z (1 + z) / (1 - z) W(s, z s), W = sum of +- Re A_h(s) A_h(z s)^* over the chiralities h, + for equal ones, over the sum of |A_h(s)|^2.
%%   The weak part: self-energies, vertices with Z and W, and boxes ZZ and WW, imaginary parts included. The imaginary part of the Z's self-energy
%%   is its width, which is in the propagator already, and is left out.
%% The box with a photon and a Z is calculated without the Z's width; its factor 1 / (s - M^2) and its logarithm log(M^2 - s) then get it.
%%
%% photons/1: the hard photons without these formulas, by a Monte Carlo loop in Rust (native/pq_nif/src/ncpair.rs) with all masses.
%%
%% Internally the W's mass is the unit, and corrections are in units of alpha / (4 pi) with alpha(0).
-module(pq_dy_nc).
-export([angular/1, correction/1, boxes/1, born/1, quarks/1, leptons/1, interference/1, weak/1, hard/2, photons/1, strength/1, input/1]).

-define(PI, 3.141592653589793).
-define(GEV2_PB, 3.893793e8).
-define(LA, {1, 100000000}).      % photon mass^2 in the boxes and the soft part; drops out
-type complex() :: {float(), float()}.

%% quark: up or down; rs, pair: energy and least mass of the lepton pair in GeV; mu_f: factorisation scale; cut: photon energy over rs / 2; nodes: angles.
%% scheme: alpha0; gf: the Z's couplings from the Fermi constant, alpha(0) for the photon's; gf_photon: alpha_photon for the exchanged photon as well, for
%% born/1 only, as the paper does not say what its correction subtracts.
%% mq, ml: masses in photons/1, ml in the leptons' photons too; radiate: whose photons photons/1 has
-spec input(map()) -> map().
input(O) ->
    P = maps:merge(#{quark => up, rs => 1000.0, pair => 50.0, gf => 1.16637e-5, alpha0 => 1 / 137.03599911, alpha_photon => 1 / 132.544, scheme => alpha0, mw => 80.425, mz => 91.1876, gz => 2.4952, mh => 150.0,
                     mt => 174.17, mb => 4.5, mc => 1.55, ms => 0.15, mu => 0.066, md => 0.066, me => 0.51099892e-3, mmu => 0.105658369, mtau => 1.77699, ml => 0.105658369, mq => 0.066, cut => 1.0e-5, nodes => 12,
                     radiate => both, points => 200000, copies => 8, seed => 1}, O),
    #{mw := W, mz := Zm, gz := G, rs := Rs, quark := Qk, alpha0 := A, gf := F, scheme := Sch} = P, #{sw := S, cw := C, z := Z} = Ew = pq_ew:model(P),
    {Q, I3} = case Qk of up -> {2 / 3, 0.5}; down -> {-1 / 3, -0.5} end, Left = fun(Qf, If) -> (If - S * S * Qf) / (S * C) end, Kz = math:sqrt(2) * F * W * W * S * S / ?PI / A,
    {Kp, K} = case Sch of alpha0 -> {1.0, 1.0}; gf -> {1.0, Kz}; gf_photon -> {maps:get(alpha_photon, P) / A, Kz} end,
    maps:merge(#{mu_f => Zm, e_min => maps:get(cut, P) * Rs / 2},
               P#{ew => Ew, s => Rs * Rs / W / W, z => Z, g => Zm * G / W / W, q => Q, i3 => I3, kp => Kp, kz => K, least => math:pow(maps:get(pair, P) / Rs, 2),
                  couplings => {Left(Q, I3), -S / C * Q, Left(-1, -0.5), S / C}}).

%% amplitudes of the lowest order at the virtuality X, for the chiralities {quark, lepton}
-spec amplitude(float(), {l | r, l | r}, map()) -> complex().
amplitude(X, H, #{q := Q, kp := Kp} = I) -> {A, B} = resonance(X, H, I), {A - Kp * Q / X, B}.
resonance(X, H, #{z := Z, g := G, kz := Kz} = I) -> {Gq, Gl} = pair(H, I), D = (X - Z) * (X - Z) + G * G, {Kz * Gq * Gl * (X - Z) / D, -Kz * Gq * Gl * G / D}.
pair({Q, L}, #{couplings := {Ql, Qr, Ll, Lr}}) -> {if Q =:= l -> Ql; true -> Qr end, if L =:= l -> Ll; true -> Lr end}.
helicities() -> [{Q, L} || Q <- [l, r], L <- [l, r]].
%% those that a correction is averaged over
helicities(I) -> case I of #{helicity := Q} -> [{Q, L} || L <- [l, r]]; _ -> helicities() end.
sign({H, H}) -> 1;
sign(_) -> -1.
%% sum over the chiralities of (+-) Re A(X) A(Y)^*
product(X, Y, Sg, I) -> lists:sum([Sg(H) * re(amplitude(X, H, I), amplitude(Y, H, I)) || H <- helicities()]).
squared(X, I) -> product(X, X, fun(_) -> 1 end, I).

%% the lowest order's sum over the chiralities, for quarks of one helicity with the option helicity
-spec strength(map()) -> float().
strength(O) -> #{s := S} = I = input(O), lists:sum([re(A, A) || H <- helicities(I), A <- [amplitude(S, H, I)]]).

%% the lowest order in pb
-spec born(map()) -> float().
born(O) -> #{s := S, alpha0 := A, mw := W} = I = input(O), ?GEV2_PB * ?PI * A * A / 9 * S / W / W * squared(S, I).

%% the four parts and their sum delta in parts of the lowest order, born and corrected in pb
-spec correction(map()) -> #{atom() => float()}.
correction(O) ->
    #{alpha0 := A, scheme := Sch} = input(O), Sch =:= gf_photon andalso error({pq_dy_nc, lowest_order_only}), U = A / 4 / ?PI, B = born(O), [Q, L, I, W] = [U * X || X <- [quarks(O), leptons(O), interference(O), weak(O)]], D = Q + L + I + W,
    #{born => B, quarks => Q, leptons => L, interference => I, weak => W, delta => D, corrected => B * (1 + D)}.

%%% Photons of one pair

%% vertex and soft photons, and hard ones: 4 Q^2 {int dz (1 + z^2) / (1 - z) [log(s / mu_f^2) + 2 log(1 - z)] sigma(z s) / sigma(s) + ..}
-spec quarks(map()) -> float().
quarks(O) ->
    #{s := S, q := Q, mu_f := F, rs := Rs, least := X0} = I = input(O), L = 2 * math:log(Rs / F), B = squared(S, I) * S, E = math:log(1 - X0),
    H = integral(fun(X) -> ((1 + X * X) * squared(X * S, I) * X * S / B - 2) / (1 - X) * (L + 2 * math:log(1 - X)) end, 1.0, I),
    4 * Q * Q * (H + 2 * L * E + 2 * E * E + 1.5 * L + ?PI * ?PI / 3 - 4).

-spec leptons(map()) -> float().
leptons(O) ->
    #{rs := Rs, ml := M, least := X0} = I = input(O), L = 2 * math:log(Rs / M),
    H = integral(fun(X) -> ((1 + X * X) * (L + math:log(X) - 1) - 2 * (L - 1)) / (1 - X) end, 1.0, I),
    4 * (H + 2 * (L - 1) * math:log(1 - X0) + 1.5 * L + ?PI * ?PI / 3 - 2).

%% photons above the cut: those of the quarks (with their mass mq), of the leptons, or the interference
-spec hard(quarks | leptons | interference, map()) -> float().
hard(What, O) ->
    #{s := S, q := Q, rs := Rs, mq := Mq, ml := Ml, cut := Cut} = I = input(O), B = squared(S, I),
    integral(case What of
                 quarks -> L = 2 * math:log(Rs / Mq), fun(X) -> 4 * Q * Q * (1 + X * X) / (1 - X) * (L - 1) * X * squared(X * S, I) / B end;
                 leptons -> L = 2 * math:log(Rs / Ml), fun(X) -> 4 * (1 + X * X) / (1 - X) * (L + math:log(X) - 1) end;
                 interference -> fun(X) -> 12 * Q * X * (1 + X) / (1 - X) * product(S, X * S, fun sign/1, I) / B end
             end, 1 - Cut, I).

%% over z from the least pair's mass to Hi: panels denser at both ends and around the resonance
integral(F, Hi, #{s := S, z := Z, g := G, least := Lo}) ->
    Xs = [X || X <- [Lo * math:pow(Hi / Lo, J / 12) || J <- lists:seq(1, 11)] ++ [1 - (1 - Lo) * math:pow(10, -J / 2) || J <- lists:seq(1, 16)]
                        ++ [(Z + Sg * G * W) / S || Sg <- [1, -1], W <- [0, 1, 2, 3, 5, 10, 30, 100, 300]], X > Lo, X < Hi],
    [_ | T] = Bs = lists:usort([Lo, Hi | Xs]), lists:sum([(B - A) / 2 * W * F((A + B) / 2 + (B - A) / 2 * X) || {A, B} <- lists:zip(lists:droplast(Bs), T), {X, W} <- pq_top_gluon:legendre(10)]).

%%% Diagrams with both pairs

%% an even number of nodes in the cosine between quark and l-, denser at both ends, with weights: {cos, weight}
angles(L) when is_list(L) -> [{Y, 1.0} || C <- L, Y <- [C, -C]];
angles(N) -> [{Z * (15 - 10 * Z * Z + 3 * Z * Z * Z * Z) / 8, W * 15 / 8 * (1 - Z * Z) * (1 - Z * Z)} || {Z, W} <- pq_top_gluon:legendre(N)].

%% {T, U, direct(T) + crossed(U), - direct(U) - crossed(T)} at every angle, for equal and for different chiralities; for the W direct and crossed apart
boxes(Masses, #{s := S, nodes := N}) ->
    X = fun pq_top_weak:exact/1, As = [YW || {Y, _} = YW <- angles(N), Y > 0],
    Vs = pq_top_weak:spread(fun({K, T}) -> {_, {R, J}} = pq_cc_oneloop:pair_box(K, X(S), X(T), Masses), {R / S, J / S} end, [{K, -S * (1 - Sg * Y) / 2} || {Y, _} <- As, {K, Sg} <- [{direct, 1}, {crossed, -1}, {direct, -1}, {crossed, 1}]]),
    lists:append(lists:zipwith(fun({Y, W}, [A, B, C, D]) -> {T, U} = {-S * (1 - Y) / 2, -S * (1 + Y) / 2}, [{T, U, W, A, B, plus(A, B), times(-1, plus(C, D))}, {U, T, W, C, D, plus(C, D), times(-1, plus(A, B))}] end, As, fours(Vs))).
fours([]) -> [];
fours([A, B, C, D | R]) -> [[A, B, C, D] | fours(R)].

%% all boxes at one energy: they depend neither on the quark nor on the scheme, and can be given to the functions here as the option boxes
-spec boxes(map()) -> map().
boxes(O) ->
    #{z := Z} = I = input(O), Zx = pq_top_weak:exact(Z), maps:from_list([{K, boxes(M, I)} || {K, M} <- [{photons, {?LA, ?LA}}, {mixed, {?LA, Zx}}, {zz, {Zx, Zx}}, {ww, {1, 1}}]]).
box(K, M, I) -> case I of #{boxes := #{K := B}} -> B; _ -> boxes(M, I) end.

%% the average of 2 Re A^* X over the angles with the lowest order's weight, over the lowest order; F: X at an angle and for a pair of chiralities
average(F, Boxes, #{s := S, nodes := L} = I) when is_list(L) ->
    maps:from_list([{1 + 2 * T / S, lists:sum([weight(H, T, U) * 2 * re(amplitude(S, H, I), F(H, B)) || H <- helicities(I)]) / lists:sum([weight(H, T, U) * re(A, A) || H <- helicities(I), A <- [amplitude(S, H, I)]])}
                    || {T, U, _, _, _, _, _} = B <- Boxes]);
average(F, Boxes, #{s := S} = I) ->
    lists:sum([W * weight(H, T, U) * 2 * re(amplitude(S, H, I), F(H, B)) || {T, U, W, _, _, _, _} = B <- Boxes, H <- helicities(I)]) / (2 / 3 * S * S * strength(I)).
weight({H, H}, _, U) -> U * U;
weight(_, T, _) -> T * T.
at({H, H}, B) -> element(6, B);
at(_, B) -> element(7, B).

-spec interference(map()) -> float() | #{float() => float()}.
interference(O) ->
    #{s := S, z := Z, g := G, q := Q, kp := Kp, cut := Cut} = I = input(O), {N, D} = ?LA, Zx = pq_top_weak:exact(Z), Bs = lists:zip(box(photons, {?LA, ?LA}, I), box(mixed, {?LA, Zx}, I)),
    % 8 Qq Ql [log(4 w^2 / la) log(t / u) + ..] for photons below w
    J = fun(X) -> V = -X / S, L = math:log(V), math:log(S * Cut * Cut * D / N) * L + L * L / 2 + pq_eps:li2(1 - V) end,
    % the Z's width in log(M^2 - s)
    Lg = {0.5 * math:log(1 + G * G / (S - Z) / (S - Z)), math:atan2(-G, Z - S) + if S > Z -> ?PI; true -> 0.0 end},
    F = fun(H, {{T, U, _, _, _, _, _} = Pp, Pz}) ->
                Res = resonance(S, H, I), lists:foldl(fun plus/2, times(-4 * Q * (J(T) - J(U)), amplitude(S, H, I)),
                    [times(Kp * Q * Q, at(H, Pp)), mul(Res, plus(times(-2 * Q * (S - Z), at(H, Pz)), times(8 * Q * math:log(T / U), Lg)))])
        end,
    Values = maps:from_list([{{T, H}, F(H, B)} || {{T, _, _, _, _, _, _}, _} = B <- Bs, H <- helicities()]),
    Av = average(fun(H, {T, _, _, _, _, _, _}) -> maps:get({T, H}, Values) end, [P || {P, _} <- Bs], I), case I of #{nodes := N0} when is_list(N0) -> Av; _ -> Av + hard(interference, O) end.

%%% The weak part

%% the weak correction and that of virtual and soft photons (below the cut) between the pairs at cosines of the angle between quark and l+, in parts of the
%% lowest order in units of alpha / (4 pi). The cosines must be positive; the result has both signs: [{cosine, weak, between}].
%% Option boxes: from boxes/1 with nodes => the cosines; option helicity, l or r: for quarks of this helicity only, and in parts of their lowest order
-spec angular(map()) -> [{float(), float(), float()}].
angular(#{cosines := Cs} = O0) ->
    O1 = O0#{nodes => [C * 1.0 || C <- Cs]}, O = case O1 of #{boxes := _} -> O1; _ -> O1#{boxes => boxes(O1)} end, {W, B} = {weak(O), interference(O)}, [{-Y, V, maps:get(Y, B)} || {Y, V} <- maps:to_list(W)].

-spec weak(map()) -> float() | #{float() => float()}.
weak(O) ->
    #{s := S, z := Z, q := Q, i3 := I3, kp := Kp, kz := Kz, scheme := Sch, ew := #{sw := Sw, cw := C, fermions := Fs} = Mo} = I = input(O), X = fun pq_top_weak:exact/1, S2 = Sw * Sw,
    [Zz, Ww] = [box(zz, {X(Z), X(Z)}, I), box(ww, {1, 1}, I)], #{ze := {_, Ze}, s := {_, Ds}, mz := {_, Dz}} = pq_ew:counterterms(Mo), {_, Dr} = pq_ew:delta_r(Mo),
    % vertices of massless fermions with their fields: a Z or a W in the loop, two W's
    {{_, Rz}, _} = pq_cc_oneloop:light_triangles(X(S), X(Z), 0), {{_, Rw}, {_, Bw}} = pq_cc_oneloop:light_triangles(X(S), 1, 0),
    Im = fun(M) -> W = M / S, -?PI * (3 + 2 * W - 2 * (1 + W) * (1 + W) * math:log(1 + 1 / W)) end, {Az, Aw} = {{Rz + math:log(Z) + 0.5, Im(Z)}, {Rw, Im(1.0)}},
    G = fun(Qf, If) -> (If - S2 * Qf) / (Sw * C) end,
    % the Z's vertex with its counterterm, but for the charge's, and the photon's vertex
    Ver = fun({Qf, If}, l) ->
                  Gf = G(Qf, If), Qp = Qf - 2 * If, Ct = (-Sw / C * Qf / (C * C) + If / (Sw * C) * (S2 - C * C) / (C * C)) * Ds,
                  {lists:foldl(fun plus/2, times(Gf * Gf * Gf, Az), [times(G(Qp, -If) / (2 * S2), Aw), {Ct + Gf / (4 * S2) + If / S2 * C / Sw * Bw, 0.0}]),
                   lists:foldl(fun plus/2, times(-Qf * Gf * Gf, Az), [times(-Qp / (2 * S2), Aw), {-Qf / (4 * S2) - If / S2 * Bw, 0.0}])};
             ({Qf, _}, r) -> Gf = -Sw / C * Qf, {plus(times(Gf * Gf * Gf, Az), {-Sw / C * Qf / (C * C) * Ds, 0.0}), times(-Qf * Gf * Gf, Az)}
          end,
    Self = fun(K) -> element(2, pq_ew:self_energy(K, S, Mo)) end, Open = [{N, Qf, If} || {N, Qf, If, M} <- Fs, S > 4 * M],
    Aa = {Self(aa), ?PI * S * lists:sum([4 / 3 * N * Qf * Qf || {N, Qf, _} <- Open])}, Mix = {Self(az), -?PI * S * lists:sum([2 / 3 * N * Qf * (G(Qf, If) - Sw / C * Qf) || {N, Qf, If} <- Open])},
    % the couplings from the Fermi constant contain Delta r
    Rr = if Sch =:= alpha0 -> 0.0; true -> Dr end,
    Common = maps:from_list([begin
                                 {Gq, Gl} = pair(H, I), {Zq, Pq} = Ver({Q, I3}, Hq), {Zl, Pl} = Ver({-1, -0.5}, Hl),
                                 Photon = times(Kp / S, plus(times(-Q, plus({2 * Ze, 0.0}, times(-1 / S, Aa))), plus(Pq, times(-Q, Pl)))),
                                 Zed = lists:foldl(fun plus/2, {Gq * Gl * (2 * Ze - Rr - (Self(zz) - Z * Dz) / (S - Z)), 0.0}, [times(Gl, Zq), times(Gq, Zl), times((Q * Gl - Gq) / S, Mix)]),
                                 {H, plus(Photon, times(1 / Gq / Gl, mul(resonance(S, H, I), Zed)))}
                             end || {Hq, Hl} = H <- helicities()]),
    add(average(fun(H, B) -> plus(maps:get(H, Common), times(Kz * math:pow(element(1, pair(H, I)) * element(2, pair(H, I)), 2), at(H, B))) end, Zz, I),
        average(fun({l, l}, B) -> times(Kz / (4 * S2 * S2), element(if I3 > 0 -> 5; true -> 4 end, B)); (_, _) -> {0.0, 0.0} end, Ww, I)).

add(A, B) when is_map(A) -> maps:map(fun(K, V) -> V + maps:get(K, B) end, A);
add(A, B) -> A + B.

%%% Photons with all masses

%% photons above e_min GeV in the centre of mass, over the lowest order in units of alpha / (4 pi)
-spec photons(map()) -> {float(), float()}.
photons(O) ->
    #{rs := Rs, mq := Mq, ml := Ml, mz := Z, gz := G, q := Q, kp := Kp, kz := Kz, couplings := {A, B, C, D}, e_min := E, pair := P, radiate := R, points := N, copies := Cp, seed := Seed} = input(O), Self = self(),
    {Q1, Q2} = case R of both -> {Q, -1}; quarks -> {Q, 0}; leptons -> {0, -1}; opposite -> {Q, 1} end,
    Par = [float(X) || X <- [Rs * Rs, Mq, Ml, Z, G, Q1, Q2, -Kp * Q, Kz * A, Kz * B, C, D, E, P]],
    Pids = [spawn_link(fun() -> _ = rand:seed(exsss, {Seed, J, 7919}), {ok, {X, _}} = pq_nif:nc_photon_sum(Par, [rand:uniform() || _ <- lists:seq(1, 5)], N), Self ! {self(), X / N} end) || J <- lists:seq(1, Cp)],
    pq_top_gluon:stat([receive {P0, X} -> X end || P0 <- Pids]).

re({A, B}, {C, D}) -> A * C + B * D.
mul({A, B}, {C, D}) -> {A * C - B * D, A * D + B * C}.
plus({A, B}, {C, D}) -> {A + C, B + D}.
times(X, {A, B}) -> {X * A, X * B}.
