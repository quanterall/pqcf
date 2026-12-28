%% One-loop electroweak corrections to the scattering of neutrinos on quarks at Q^2 far below the W's mass^2, https://arxiv.org/abs/hep-ph/0407203:
%%   {cc, nu}: nu q -> l- q';  {cc, antinu}: antinu q -> l+ q';  {nc, nu}, {nc, antinu}: (anti)nu q -> (anti)nu q.
%% y = p1.(p2 + k) / p1.k1 is measured from the hadrons with the photon, s = (k1 + p1)^2, Q^2 = y s. Relative to the lowest order with the Fermi
%% constant, in units of alpha / pi where nothing else is said.
%%
%% closed/3 and parts/2 are the paper's formulas. In the virtual part for antineutrinos the paper prints 4 (4 - Q1 + Q1^2) zeta2; the parts add up to
%% its total only with 4 (2 - Q1)^2 zeta2, which is also the neutrino's formula with Q1 -> - Q1. parts/2 has the latter, misprint/1 the difference.
%% leading/3: logarithms (alpha L / (2 pi))^n of the charged lepton's mass; convolution/2 gives them from the splitting function, and for n = 2 and
%% antineutrinos a term - 4 (1 - y)^2 ln y ln(1 - y) that the paper does not have.
%%
%% diagrams/3 calculates the same without these formulas: vertices, self-energies and boxes of pq_cc_oneloop at s = 10^-3 MW^2 and small masses,
%% soft photons, and hard ones by Monte Carlo (native/pq_nif/src/nudis.rs). neutral/3 does so for the couplings of the neutral current: with the
%% constants 4 and - 1 of the boxes of two left-handed fermions at low energy and - 1 and 4 for a right-handed quark.
-module(pq_nu_dis).
-export([closed/3, parts/2, misprint/1, msbar/2, leading/3, convolution/2, radiator/3, diagrams/3, neutral/3, neutral_closed/3, percent/3, input/1]).

-define(PI, 3.141592653589793).
-define(Z2, 1.6449340668482264).
-type process() :: {cc | nc, nu | antinu}.
%% s, z = MZ^2, quark, lepton: masses^2 of the incoming quark and the charged lepton; q: the incoming quark's charge; gl, gr for nc
-type par() :: #{s := number(), y := number(), z => number(), quark := number(), lepton => number(), q := number(), gl => number(), gr => number()}.
-export_type([process/0, par/0]).

%%% The paper's formulas

%% the sum of virtual, soft and hard photons; without the weak corrections for nc
-spec closed(process(), par(), none | msbar) -> float().
closed(Pr, #{s := S, y := Y, quark := M1, q := Q} = Par, Sub) -> total(Pr, Par) - case Sub of none -> 0.0; msbar -> msbar(Q, math:log(Y * S / M1)) end.

total({cc, nu}, #{s := S, y := Y, z := Z, quark := M1, lepton := Ml, q := Q}) ->
    {Ly, L1, Lz, D} = logs(S, Y, Z),
    -1.5 * Lz + (0.75 - Y / 2 - L1 / 2 + Ly) * math:log(S / Ml) + L1 * Ly / 2 - 1.5 * D - Ly * Ly / 2 - L1 * L1 / 2 + (1 - Y) * L1 - 1.75 * Ly + Y * Ly / 2 + 1.25 * Y + 0.5 + 2 * ?Z2
        + Q * (3 - 1.5 * Lz + ?Z2 - L1 * Ly - 2 * D) + Q * Q * (-2 / 3 * math:log(Y * S / M1) + 23 / 72 - 5 / 12 * Y + Y * Y / 24 - ?Z2);
total({cc, antinu}, #{s := S, y := Y, z := Z, quark := M1, lepton := Ml, q := Q}) ->
    {Ly, L1, Lz, D} = logs(S, Y, Z), R = (1 - Y) * (1 - Y),
    ((R * (Ly - L1) - Y / 2 + 0.75) * math:log(S / Ml) + R * (2 * ?Z2 - D + L1 * Ly - Ly * Ly / 2 - L1 * L1) + (-1.75 + 2.5 * Y - Y * Y) * (Ly - L1) - 1.25 + Y
     + Q * (0.5 - 2.5 * Y + 1.75 * Y * Y - 1.5 * R * (Lz + L1) + R * (2 * D + L1 * Ly - ?Z2)) + Q * Q * (-2 / 3 * R * math:log(Y * S / M1) - R * ?Z2 - Y * Y / 18 - 2 / 9 * Y + 23 / 72)) / R;
total({nc, antinu}, #{gl := Gl, gr := Gr} = Par) -> total({nc, nu}, Par#{gl := Gr, gr := Gl});
total({nc, nu}, #{s := S, y := Y, quark := M1, q := Q, gl := Gl, gr := Gr}) ->
    X = 1 - Y, R = X * X, L = 2 / 3 * math:log(Y * S / M1),
    Q * Q * (Gr * Gr * (-R * L - R / 18 + X / 3 + 1 / 24 - ?Z2 * R) + Gl * Gl * (-L + R / 24 + X / 3 - 1 / 18 - ?Z2)) / (Gl * Gl + Gr * Gr * R).

logs(S, Y, Z) -> {math:log(Y), math:log(1 - Y), math:log(S / Z), dilog(Y)}.
dilog(X) -> element(1, pq_triangle:li2({float(X), 0.0})).

%% {virtual, soft, hard} with a photon mass^2 la, soft photons up to the energy w in the rest frame of the final quark of mass^2 m2: wm = 2 w m2^(1/2)
-spec parts(process(), map()) -> {float(), float(), float()}.
parts({cc, Nu}, #{s := S, y := Y, z := Z, quark := M1, lepton := Ml, m2 := M2, la := La, wm := Wm, q := Q0}) ->
    % virtual and soft photons know the antineutrino only by the sign of the quarks' charges
    Q = case Nu of nu -> Q0; antinu -> -Q0 end, {Ly, L1, Lz, D} = logs(S, Y, Z), [A, B, C, Lw, Ll] = [math:log(X) || X <- [Y * S / M1, S / M2, S / Ml, S / Wm, S / La]], P = (1 + Q) * (1 + Q), R = (1 - Y) * (1 - Y),
    Ir = Q * Q / 2 * A + P / 2 * B + C / 2 + (Q + Q * Q / 2) * Ly - Q * L1 - 1 - Q - Q * Q,
    V = -Ir * Ll + (Q * Q * A * A + P * B * B + C * C + C + Q * Q * (1 - 2 * Ly) * A + P * B) / 4
        - (Q * (2 + Q) * Ly * Ly - 2 * Q * L1 * L1 - Q * (6 + 5 * Q) * Ly) / 4 + (2 + Q) * (2 + Q) * ?Z2
        + case Nu of nu -> -(6 * Q * L1 + 1 + Q + 8 * Q * Q) / 4 - 1.5 * (1 + Q) * Lz; antinu -> (-8 + 15 * Q0 - 8 * Q * Q) / 4 - 1.5 * Q0 * Lz end,
    Soft = Ir * Ll - 2 * Ir * Lw - (Q * Q * A * A - P * B * B + C * C - 2 * Q * Q * (1 - Ly) * A + 2 * P * B - 2 * C) / 4 - Q * (2 + Q) * Ly * Ly / 4 - Q * L1 * L1 / 2 + Q * Ly * L1 + Q * Q * Ly / 2
        - (1 + Q + Q * Q) * ?Z2 + P,
    H = 2 * Ir * Lw - P * B * B / 2 + P * B / 4 - Q * Q * (17 / 12 - Ly) * A - P * ?Z2
        + case Nu of
              nu -> (2 * Ly - L1 - Y) * C / 2 - (0.5 - Q - Q * Q / 2) * Ly * Ly - L1 * L1 / 2 + (0.5 - 2 * Q) * L1 * Ly - (1.75 - Y / 2 + 1.5 * Q + 1.75 * Q * Q) * Ly + (1 - Y + 1.5 * Q) * L1
                        - (1.5 + 2 * Q) * D - (1 - 5 * Y - 5 * Q - (95 / 18 - 5 / 3 * Y + Y * Y / 6) * Q * Q) / 4;
              antinu -> ((R * (Ly - L1) + Y - 0.75 * Y * Y) * C + (-1.75 + 2.5 * Y - Y * Y) * (Ly - L1) - 0.25 - Y + Y * Y + Q0 * (Y - 1.25) + Q * Q * (95 / 72 - 20 / 9 * Y + 17 / 18 * Y * Y)) / R
                            - (1 + 2 * Q0 - Q * Q) * Ly * Ly / 2 - L1 * L1 + (1 + 2 * Q0) * L1 * Ly + (1.5 * Q0 - 1.75 * Q * Q) * Ly - 1.5 * Q0 * L1 - (1 - 2 * Q0) * D
          end,
    {V, Soft, H};
parts({nc, antinu}, #{gl := Gl, gr := Gr} = Par) -> parts({nc, nu}, Par#{gl := Gr, gr := Gl});
parts({nc, nu}, #{s := S, y := Y, quark := M1, m2 := M2, la := La, wm := Wm, q := Q, gl := Gl, gr := Gr}) ->
    [A, B, C, Lw, Ll] = [math:log(X) || X <- [Y * S / M1, Y * S / M2, S / M2, S / Wm, Y * S / La]], Ly = math:log(Y), X = 1 - Y, R = X * X, Lwl = math:log(Wm * Wm / M2 / La) / 2,
    {Q * Q * (-Ll * (A + B - 2) / 2 + (A * A + B * B + A + B) / 4 - 2 + ?Z2), -Q * Q * (Lwl * (2 - A - B) + (A + B) * (A + B) / 4 - (A + B) / 2 + ?Z2 - 1),
     Q * Q * (Lw * (C + A + Ly - 2) + Ly * A - 17 / 12 * A - C * C / 2 + C / 4 + Ly * Ly / 2 - ?Z2 - 1.75 * Ly + 17 / 18 + (X / 3 * (Gl * Gl + Gr * Gr) + (Gl * Gl * R + Gr * Gr) / 24) / (Gl * Gl + Gr * Gr * R))}.

%% the printed virtual part for antineutrinos minus the right one
-spec misprint(number()) -> float().
misprint(Q) -> 3 * ?Z2 * Q.

%% what the MS-bar scheme at the scale Q takes away, L = log(Q^2 / m^2)
-spec msbar(number(), number()) -> float().
msbar(Q, L) -> Q * Q / 2 * (-4 / 3 * L - 17 / 9).

%% the coefficient of (alpha L / (2 pi))^n, relative to the lowest order: {printed, antinu} is without the missing term
-spec leading(1 | 2, nu | antinu | {printed, antinu}, float()) -> float().
leading(1, nu, Y) -> 2 * math:log(Y) - math:log(1 - Y) + 1.5 - Y;
leading(1, antinu, Y) -> 2 * (math:log(Y) - math:log(1 - Y)) + (1.5 - Y) / (1 - Y) / (1 - Y);
leading(2, nu, Y) ->
    {A, B} = {math:log(Y), math:log(1 - Y)}, (4 * A * A - 4 * A * B + B * B / 2 - 4 * ?Z2 + (6 - 4 * Y) * A + (3 * Y - 4) * B + 2.25) / 2 + leading(1, nu, Y) / 3;
leading(2, antinu, Y) -> leading(2, {printed, antinu}, Y) - 2 * math:log(Y) * math:log(1 - Y);
leading(2, {printed, antinu}, Y) ->
    {A, B} = {math:log(Y), math:log(1 - Y)}, R = (1 - Y) * (1 - Y),
    2 * (dilog(1 - Y) + A * A + B * B / 2 - 2 * ?Z2) + ((6 - 4 * Y) * A + (Y - 1.5) * B + 2.25 - 2 * Y) / 2 / R + leading(1, antinu, Y) / 3.

%% int_(1-y)^1 dx P(x) G((x + y - 1) / x) / x, P = [(1 + x^2) / (1 - x)]_+: the lepton keeps the part x of its energy
-spec convolution(fun((float()) -> float()), float()) -> float().
convolution(G, Y) ->
    lists:sum([begin X = 1 - Y * V, W * ((1 + X * X) * G(Y * U / X) / X - 2 * G(Y)) / V end || {U, V, W} <- exponential(), V > 1.0e-13]) + G(Y) * (2 * math:log(Y) + 1.5).

%% {u, 1 - u, weight} on (0, 1), double exponential
exponential() -> [{1 / (1 + math:exp(-2 * A)), 1 / (1 + math:exp(2 * A)), ?PI / 256 * math:cosh(T) / math:pow(math:cosh(A), 2)} || J <- lists:seq(-256, 256), T <- [J / 64], A <- [?PI / 2 * math:sinh(T)], abs(A) < 300].

%% leading/3 from the convolutions
-spec radiator(1 | 2, nu | antinu, float()) -> float().
radiator(1, Nu, Y) -> convolution(born(Nu), Y) / (born(Nu))(Y);
radiator(2, Nu, Y) -> B = born(Nu), F = fun(X) -> leading(1, Nu, X) * B(X) end, (convolution(F, Y) / 2 + F(Y) / 3) / B(Y).
born(nu) -> fun(_) -> 1.0 end;
born(antinu) -> fun(Y) -> (1 - Y) * (1 - Y) end.

%% the whole in per cent of the lowest order, as in the paper's figures: MS-bar, second order logarithms; alpha: the coupling of the corrections
-spec percent(process(), par(), map()) -> float().
percent({cc, Nu} = Pr, #{s := S, y := Y, lepton := Ml} = Par, #{alpha := Al}) -> X = Al / 2 / ?PI * math:log(S / Ml), 100 * (Al / ?PI * closed(Pr, Par, msbar) + X * X * leading(2, Nu, Y));
percent({nc, Nu} = Pr, #{y := Y} = Par0, #{alpha := Al, i3 := I, q2 := Q2} = O) ->
    #{sw2 := S2} = M = input(O), Q = maps:get(q, Par0), {Rh, Ka} = neutral_closed(Q2, {Q, I}, M), K = Al / 4 / ?PI / S2, {R, Kp} = {1 + K * Rh, 1 + K * Ka},
    {Gl, Gr} = {I - Q * S2, -Q * S2}, {Tl, Tr} = {R * (I - Q * S2 * Kp), -R * Kp * Q * S2}, {A, B, C, D} = case Nu of nu -> {Gl, Gr, Tl, Tr}; antinu -> {Gr, Gl, Tr, Tl} end, X = (1 - Y) * (1 - Y),
    100 * (Al / ?PI * closed(Pr, Par0#{gl => Gl, gr => Gr}, msbar) + (C * C + D * D * X) / (A * A + B * B * X) - 1).

%%% The couplings of the neutral current

%% PDG 2002, as in https://arxiv.org/abs/hep-ph/0310364; GeV
input(O) ->
    P = maps:merge(#{mw => 80.423, mz => 91.1876, mh => 115.0, mt => 174.3, mb => 4.3, mc => 1.2, ms => 0.15, mu => 0.066, md => 0.066, me => 0.510998902e-3, mmu => 0.105658357, mtau => 1.77699}, O),
    W = maps:get(mw, P), Z = maps:get(mz, P), P#{sw2 => 1 - W * W / Z / Z, ew => pq_ew:model(P)}.

%% {rho - 1, kappa - 1} in units of alpha / (4 pi sw^2) as printed, with the charge for the paper's c_f and the muon next to the neutrino
-spec neutral_closed(number(), {number(), number()}, map()) -> {float(), float()}.
neutral_closed(Q2, {Q, I}, #{ew := #{z := Z, h := H, fermions := Fs} = Mo, sw2 := S2, mw := W, mt := Mt, mmu := Mm}) ->
    C2 = 1 - S2, Hz = H / Z, #{s := {_, Ds}} = pq_ew:counterterms(Mo), K = Q2 / W / W, X = I / 2 - S2 * Q + 4 * I * S2 * S2 * Q * Q,
    {0.75 * (math:log(C2) / S2 + H * (math:log(Hz) / (1 - Hz) - math:log(H) / (1 - H)) + 1 - 4 * I - 4 / C2 * X + Mt * Mt / W / W),
     2 * Ds * S2 - 3.5 + 3 * I - 2 / 3 * C2 + 3 / C2 * (X - S2 * Q / 2) + 2 * loop(K, Mm * Mm / W / W) - 2 * lists:sum([N * Qf * (If - 2 * Qf * S2) * loop(K, M) || {N, Qf, If, M} <- Fs, Qf /= 0])}.
%% 2 int_0^1 dx x (1 - x) log(m^2 + k x (1 - x))
loop(K, M) -> 2 * lists:sum([begin X = 1 / (1 + math:exp(-J / 8)), P = X * (1 - X), P / 8 * P * math:log(M + K * P) end || J <- lists:seq(-320, 320)]).

%% the same from the diagrams at Q2 GeV^2, with the poles of the left- and the right-handed coupling: {rho - 1, kappa - 1, {Pole, Pole}}
-spec neutral(number(), {number(), number()}, map()) -> {float(), float(), {float(), float()}}.
neutral(Q2, {Q, I}, #{ew := #{sw := Sw, cw := C, z := Z} = Mo, mw := W}) ->
    S2 = Sw * Sw, S = -Q2 / W / W, P = 1 / (S - Z), G = fun(Qf, If) -> (If - S2 * Qf) / (Sw * C) end, Gn = G(0, 0.5), Gr = -Sw / C * Q, #{ze := Ze, s := Ds, mz := Dz} = pq_ew:counterterms(Mo), {_, Dr} = pq_ew:delta_r(Mo),
    {Az, _} = pq_cc_oneloop:light_triangles(exact(S), exact(Z), 0), {Aw, Bw} = pq_cc_oneloop:light_triangles(exact(S), 1, 0),
    % 2 B1 + 1 of a massless fermion's field
    {Fz, Fw} = {{-1.0, math:log(Z) + 0.5}, {-1.0, 0.5}},
    Left = fun(Qf, If) -> sum([scale(math:pow(G(Qf, If), 3), add(Az, Fz)), scale(G(Qf - 2 * If, -If) / (2 * S2), Aw), scale(G(Qf, If) / (2 * S2), Fw), scale(If / S2 * C / Sw, Bw)]) end,
    % the counterterm of the coupling without the charge's, and the neutrino's photon through the W and the electron
    Dg = fun(Qf, If) -> scale(-Sw / C * Qf / (C * C) + If / (Sw * C) * (S2 - C * C) / (C * C), Ds) end, Photon = scale(1 / (2 * S2), sum([Bw, scale(-1, Aw)])),
    Self = scale(-P, sum([pq_ew:self_energy(zz, S, Mo), scale(-Z, Dz)])),
    Amp = fun(Gs, Ct, V, Box) ->
                  scale(Sw * C / Gn / P, sum([scale(Gn * Gs * P, sum([Self, scale(2, Ze), {0.0, -Dr}])), scale(P, sum([scale(Gs, add(Dg(0, 0.5), Left(0, 0.5))), scale(Gn, add(Ct, V))])),
                                              scale(Gn * Q * P / S, pq_ew:self_energy(az, S, Mo)), scale(Q / S, Photon), {0.0, Box}]))
          end,
    Gl = G(Q, I), {Pl, L} = Amp(Gl, Dg(Q, I), Left(Q, I), 3 * Gn * Gn * Gl * Gl / Z + if I > 0 -> -1; true -> 4 end / (4 * S2 * S2)),
    {Pr, R} = Amp(Gr, Dg(Q, 0), scale(Gr * Gr * Gr, add(Az, Fz)), -3 * Gn * Gn * Gr * Gr / Z), Rho = (L - R) / I, {S2 * Rho, S2 * (-R / S2 / Q - Rho), {Pl, Pr}}.

%%% The photonic corrections from diagrams

%% s, y, q; masses^2 in units of the W's: mass, one for all; cut on (p2 + k)^2 / m^2 - 1; for nc the correction to one chirality of the quark:
%% {nc, nu} left, {nc, antinu} right for neutrinos
-spec diagrams(process(), map(), map()) -> #{atom() => float()}.
diagrams({K, Nu} = Pr, #{y := Y, q := Q} = Par, O) ->
    #{s := S, mass := {Mn, Md} = Mass, cut := Cut, points := N, copies := Cp, seed := Seed, ew := #{z := Z} = Mo, la := {Ln, Ld} = La} =
        maps:merge(#{s => 1.0e-3, mass => {1, 100000000}, cut => 1.0e-4, points => 400000, copies => 8, seed => 1, la => {1, 10000000000000000000}, ew => maps:get(ew, input(#{}))}, maps:merge(O, maps:with([s], Par))),
    M2 = Mn / Md, M = math:sqrt(M2), {Pole, V} = virtual(Pr, S, Y, Q, Mass, La, Mo), {D12, D2, D1} = {(Y * S + 2 * M2) / 2, S / 2, (1 - Y) * S / 2}, Sg = case Nu of nu -> 1; antinu -> -1 end,
    {Q2, Ql} = case K of cc -> {Q + Sg, -Sg}; nc -> {Q, 0} end,
    Soft = pq_top_weak:soft({[{-Q, D12 / M, M2}, {Q2, M, M2}, {Ql, D2 / M, M2}], [{1, 2, D12}, {2, 3, D2}, {1, 3, D1}]}, M * Cut / 2, La) / 4, Self = self(),
    Pids = [spawn_link(fun() -> _ = rand:seed(exsss, {Seed, J, 7919}), {ok, {X, _}} = pq_nif:nu_photon_sum({Nu =:= antinu, K =:= nc}, [float(A) || A <- [S, Y, M, M, M, 1, Q, Cut]], [rand:uniform() || _ <- [1, 2, 3]], N), Self ! {self(), X / N} end)
            || J <- lists:seq(1, Cp)],
    {H, E} = pq_top_gluon:stat([receive {P, X} -> X end || P <- Pids]),
    #{pole => Pole, virtual => V, soft => Soft, hard => H, error => E, total => V + Soft + H, par => Par#{s => S, z => Z, quark => M2, lepton => M2, m2 => M2, la => Ln / Ld, wm => M2 * Cut}}.

virtual({cc, Nu}, S, Y, Q, M, La, Mo) ->
    {U, Qt} = case Nu of nu -> {-(1 - Y) * S, Q + 1}; antinu -> {S, Q} end, D = #{t => M, mb => M, ml => M, la => La, qu => 0, qd => -1, qt => Qt, qb => Qt - 1, model => Mo}, {_, Dr} = pq_ew:delta_r(Mo),
    scale(0.25, sum([pq_cc_oneloop:two_light_pairs(exact(-Y * S), D), pq_cc_oneloop:photon_boxes(exact(-Y * S), exact(U), D), pq_cc_oneloop:z_boxes(exact(-Y * S), exact(U), D), {0.0, -2 * Dr}]));
%% a massive fermion's vertex and field, on-shell
virtual({nc, _}, S, Y, Q, {N, D} = M, {Ln, Ld} = La, _) ->
    {A, _} = pq_cc_oneloop:light_triangles(exact(-Y * S), La, M), Lm = math:log(N / D), scale(Q * Q / 2, add(A, {-1.0, Lm - 2 * (math:log(Ln / Ld) - Lm) - 4})).

exact(X) -> pq_top_weak:exact(X).
scale(K, {A, B}) -> {K * A, K * B}.
add({A, B}, {C, D}) -> {A + C, B + D}.
sum(L) -> lists:foldl(fun add/2, {0.0, 0.0}, L).
