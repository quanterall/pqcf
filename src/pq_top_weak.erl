%% The top quark's decay t -> b f f' with the complete one-loop electroweak correction, and the approximations that multiply the decays
%% t -> W b and W -> f f': https://arxiv.org/abs/0903.1533. alpha(0) scheme, the b quark and the light pair without masses in the result.
%%
%% width/1: diagrams (pq_cc_oneloop) and photons below an energy cut, averaged over the W's virtuality S and the pair's angle with the
%% lowest order's weight, and harder photons by a Monte Carlo loop, in Rust (native/pq_nif/src/topline.rs) or here. The diagrams need the
%% Rust library (pq_ibp). The W's width is only in
%% the Breit-Wigner factor of the lowest order; the diagrams have logarithms log|S - M^2| next to the resonance.
%% Internally the W's mass is the unit, and corrections are in units of alpha / (4 pi).
%%
%% resonance/2: the factor of log|S - M^2|. Photons that are exchanged, or emitted and absorbed, between the stages t -> W b and W -> f f'
%% give it, so it is the integral of the product of their classical currents over the photon's direction; the diagrams agree with it.
%% log_shift/2: a width G / N in the logarithm, log|S - M^2| -> log|S - M^2 + i M G / N|, adds to the average over the Breit-Wigner factor
%%   1 / pi int dx / (1 + x^2) log|1 + i / (N x)| = log(1 + 1 / N)
%% times that factor. With N = 1 and G -> 0 the total is the sum of the corrections of the two decays: photons do not connect the two stages.
%%
%% decay/2: the two decays with the W on its shell, photon emission by Gauss-Legendre.
-module(pq_top_weak).
-export([photons/1, fermi/1, width/1, born/1, virtual/1, boxes/1, hard/1, decay/2, resonance/2, log_coefficient/1, log_shift/2, cascade/1, pole_born/2, unit/1, input/1, soft/2, soft/3, four/4, spread/2, exact/1]).

-define(PI, 3.141592653589793).
-define(LA, {1, 100000000000000}).      % photon mass^2 in the diagrams and the soft part; drops out
-type estimate() :: {float(), float()}.

%% pair: leptons or quarks; mass: the regulating masses of b, f, f' over the W's; cut: photon energy over the W's mass in the top quark's
%% rest frame; nodes: {next to the resonance, tails, angle}
input(O) ->
    D = #{alpha => 1 / 137.03599911, mw => 80.403, mz => 91.1876, mh => 120.0, gw => 2.141, mt => 174.2, pair => leptons, mass => {1, 1000}, cut => 1.0e-5,
          nodes => {5, 4, 6}, points => 1000000, copies => 8, seed => 1, backend => auto,
          fermions => #{mb => 4.7, mu => 0.062, md => 0.083, ms => 0.215, mc => 1.5, me => 0.51099892e-3, mmu => 0.105658369, mtau => 1.77699}},
    #{mw := W, mz := Z, mh := H, mt := Mt, gw := G, pair := P, mass := {A, B}} = M = maps:merge(D, O),
    {Qu, Qd, Nc} = case P of leptons -> {0, -1, 1}; quarks -> {2 / 3, -1 / 3, 3} end,
    X = Mt / W, M#{t => X * X, g => G / W, qu => Qu, qd => Qd, colours => Nc, m2 => {A * A, B * B}, ew => pq_ew:model(maps:merge(maps:get(fermions, M), #{mw => W, mz => Z, mh => H, mt => Mt}))}.

diagrams(#{t := T, qu := Qu, qd := Qd, m2 := M2, ew := Ew}) -> #{t => exact(T), qu => Qu, qd => Qd, la => ?LA, mb => M2, ml => M2, model => Ew}.

%% alpha / (4 pi)
-spec unit(map()) -> float().
unit(O) -> #{alpha := A} = input(O), A / (4 * ?PI).

%% lowest order in GeV, the parts of the correction in units of alpha / (4 pi), and the correction in parts of the lowest order
-spec width(map()) -> #{born := float(), virtual := float(), boxes := float(), hard := estimate(), delta := estimate(), one_loop := estimate()}.
width(O) ->
    B = born(O), V = virtual(O), Z = boxes(O), {H, E} = hard(O), U = unit(O), D = U * (V + Z + H), Dd = U * E,
    #{born => B, virtual => V, boxes => Z, hard => {H, E}, delta => {D, Dd}, one_loop => {B * (1 + D), B * Dd}}.

-spec born(map()) -> float().
born(O) -> I = #{mw := W, mz := Z, mt := Mt, gw := G, alpha := A, colours := C} = input(O), _ = I, pq_top_gluon:born(#{mw => W, mz => Z, mt => Mt, gw => G, alpha => A, colours => C, mb => 0.0, m1 => 0.0, m2 => 0.0}).

%% all diagrams but the boxes with a Z, and photons below the cut
-spec virtual(map()) -> float().
virtual(O) ->
    I = #{t := T, cut := Cut} = input(O), D = diagrams(I),
    average(I, fun(S, Us) ->
                   {_, A} = pq_cc_oneloop:by_virtuality(exact(S), D, off_shell),
                   [begin {_, B} = pq_cc_oneloop:photon_boxes(exact(S), exact(U), D), A + B + soft(four(S, U, T, I), Cut) end || U <- Us]
               end).

%% boxes with a Z: they vanish on the resonance
-spec boxes(map()) -> float().
boxes(O) ->
    I = input(O), D = diagrams(I),
    average(I#{nodes => {3, 3, 3}}, fun(S, Us) -> [element(2, pq_cc_oneloop:z_boxes(exact(S), exact(U), D)) || U <- Us] end).

%% over S and U = (pt - pf)^2 with the lowest order's weight (T - S)(T - S - U)(S + U) / |S - 1 + i G|^2. The diagrams have logarithms of S - 1
%% and of both ends in U: nodes evenly in the angle of the Breit-Wigner factor up to |S - 1| = 0.3, in log|S - 1| beyond, U with 3 x^2 - 2 x^3
average(#{t := T, g := G, nodes := {Nr, Nt, Ny}}, F) ->
    D = 0.3, A = math:atan(D / G),
    Ps = [{1 + G * math:tan(E * X), A * W * G * (1 + math:pow(math:tan(E * X), 2))} || E <- [-A, A], {X, W} <- gauss(Nr)]
        ++ [begin L = math:log(Hi / D), X1 = D * math:exp(L * X), {1 + Sg * X1, X1 * L * W} end || {Sg, Hi} <- [{-1, 1.0}, {1, T - 1}], {X, W} <- gauss(Nt)],
    Ys = [{X * X * (3 - 2 * X), 6 * X * (1 - X) * W} || {X, W} <- gauss(Ny)],
    R = spread(fun({S, Ws}) ->
                       Us = [Y * (T - S) || {Y, _} <- Ys], L = [Ws * W * (T - S) * (T - S - U) * (S + U) / ((S - 1) * (S - 1) + G * G) || {{_, W}, U} <- lists:zip(Ys, Us)],
                       {lists:sum(L), lists:sum([A1 * B || {A1, B} <- lists:zip(L, F(S, Us))])}
               end, Ps),
    lists:sum([B || {_, B} <- R]) / lists:sum([A1 || {A1, _} <- R]).

%%% Soft photons, energy below E in the first particle's rest frame, - 2 / (4 pi) int d^3k / w J^2 in units of alpha / (4 pi), W's mass 1

%% {particles, scalar products}: the incoming one first, {charge with the sign of its current, energy, mass^2}
soft(L, E) -> soft(L, E, ?LA).
%% and with another mass^2 of the photon
soft({Ps, Ds}, E, {N, M}) ->
    L = math:log(4 * E * E * M / N), T = list_to_tuple(Ps),
    Line = fun(En, M2) -> X = math:sqrt(max(0.0, En * En - M2)) / En, (L + if X < 1.0e-7 -> -2.0; true -> math:log(M2 / (En * En * (1 + X) * (1 + X))) / X end) / M2 end,
    Self = lists:sum([Q * Q * M2 * Line(En, M2) || {Q, En, M2} <- Ps, Q /= 0]),
    Cross = lists:sum([begin
                           {Q1, E1, M1} = element(I, T), {Q2, E2, M2} = element(J, T),
                           if Q1 == 0; Q2 == 0 -> 0.0;
                              true ->
                                  % the integrand falls off beyond the logarithm of 2 D / M
                                  N1 = if min(M1, M2) < 1.0e-7 * abs(D) -> 300; true -> 140 end,
                                  2 * Q1 * Q2 * D * 0.25 * lists:sum([begin X = 1 / (1 + math:exp(-K / 4)), Y = 1 / (1 + math:exp(K / 4)), X * Y * Line(X * E1 + Y * E2, X * X * M1 + Y * Y * M2 + 2 * X * Y * D) end || K <- lists:seq(-N1, N1)])
                           end
                       end || {I, J, D} <- Ds]),
    -2 * (Self + Cross).

four(S, U, T, #{qu := Qu, qd := Qd, m2 := {N, D}}) ->
    M = math:sqrt(T), B = N / D,
    {[{-2 / 3, M, T}, {-1 / 3, (T - S) / 2 / M, B}, {Qu, (T - U) / 2 / M, B}, {-Qd, (S + U) / 2 / M, B}],
     [{1, 2, (T - S) / 2}, {1, 3, (T - U) / 2}, {1, 4, (S + U) / 2}, {2, 3, (T - S - U) / 2}, {2, 4, U / 2}, {3, 4, S / 2}]}.

%%% Hard photons in t -> b f f'

-spec hard(map()) -> estimate().
hard(O) ->
    I = #{alpha := Al, mw := W, mz := Z, gw := Gw, mt := Mt, qu := Qu, qd := Qd, mass := {A, B}, cut := Cut, points := N, copies := Cp, seed := Seed, backend := Be, colours := Nc} = input(O),
    G2 = 4 * ?PI * Al / (1 - W * W / Z / Z), M = A / B * W, Self = self(), K = maps:get(alpha, I) / (4 * ?PI) * born(O),
    Par = [Mt, M, M, M, W, Gw, G2 * G2 / 4 * Nc * 4 * ?PI * Al, Cut * W, 2 / 3, -1 / 3, Qu, Qd],
    Pids = [spawn_link(fun() -> _ = rand:seed(exsss, {Seed, J, 7919}), U = [rand:uniform() || _ <- [1, 2, 3, 4, 5]], Self ! {self(), (copy(Be, true, Par, U, N, 0.0) + copy(Be, false, Par, U, N, 0.0)) / N / K} end)
            || J <- lists:seq(1, Cp)],
    pq_top_gluon:stat([receive {P, X} -> X end || P <- Pids]).

copy(erlang, Heavy, Par, U, N, S) -> loop(N, U, pq_top_gluon:step(5), Heavy, Par, S);
copy(Backend, Heavy, Par, U, N, S) ->
    try native(Heavy, Par, U, N, S)
    catch error:nif_not_loaded when Backend =:= auto -> copy(erlang, Heavy, Par, U, N, S)
    end.
native(_, _, _, 0, S) -> S;
native(Heavy, [Mt, Mb, Mu, Md | Rest] = Par, U, N, S) -> K = min(N, 1000000), {ok, {X, U1}} = pq_nif:top_photon_sum({0, Heavy}, [0.0, Mt, Mb, Mu, Md, 0.0 | Rest], U, K), native(Heavy, Par, U1, N - K, S + X).

%% the loop of topline.rs: the W radiates too, and the points along b and along the pair share the integrand
loop(0, _, _, _, _, S) -> S;
loop(J, U, A, Heavy, [Mt, Mb, Mu, Md, Mw, Gw, C, Cut, Qt, Qb, Qu, Qd] = Par, S) ->
    X = lists:zipwith(fun(P, Q) -> Y = P + Q, if Y >= 1 -> Y - 1; true -> Y end end, U, A), W2 = Mw * Mw, Mg = Mw * Gw,
    Matrix = fun(S0, S1, [T, B, Fd, Fu] = Legs, K) ->
                 N0 = (S0 - W2) * (S0 - W2) + Mg * Mg, N1 = (S1 - W2) * (S1 - W2) + Mg * Mg, Eik = fun(Q, {_, P, _}) -> if Q == 0 -> 0.0; true -> 1 / pq_top_gluon:dot(P, K) end end,
                 H = Eik(1, B) / N1, L = (Eik(Qd, Fd) + Eik(Qu, Fu)) / N0, _ = T,
                 case Heavy of true -> H * N1; false -> L * N0 end / (H + L) * four_fermion(Legs, [Qt, Qb, Qu, Qd], K, {W2, Mg})
             end,
    loop(J - 1, X, A, Heavy, Par, S + pq_top_gluon:decay(Heavy, false, [0.0, Mt, Mb, Mu, Md, 0.0, Mw, Gw, C, Cut], X, Matrix)).

four_fermion([T, B, Fd, Fu], [Qt, Qb, Qu, Qd], K, {W2, Mg}) ->
    P1 = plus(element(2, Fd), 1, element(2, Fu)), P0 = plus(P1, 1, K), D = fun(P) -> inv({pq_top_gluon:dot(P, P) - W2, Mg}) end, Mc = inv({W2, -Mg}),
    Tops = [transverse(J, P0, Mc) || J <- pq_top_gluon:plain(T, B)], Pairs = [transverse(J, P1, Mc) || J <- pq_top_gluon:plain(Fd, Fu)],
    lists:sum([amplitudes(lists:zip(Tops, pq_top_gluon:radiating(T, B, K, E, {0, 0}, {Qt, Qb})), lists:zip(Pairs, pq_top_gluon:radiating(Fd, Fu, K, E, {0, 0}, {Qd, Qu})), {P0, P1, K, E}, {D(P0), D(P1)})
               || E <- pq_top_gluon:pols(K)]).

%% sum of |A|^2 over currents {without, with a photon} of the stages; the W's momenta P0 before and P1 after the photon, their propagators D
amplitudes(As, Bs, {P0, P1, K, E}, {D0, D1}) ->
    Dot = fun pq_top_gluon:mink8/2, Ec = real(E), Eq = pq_top_gluon:dot(E, plus(P0, 1, P1)), Kq = real(plus(K, -1, P1)), Kp = real(plus(scale(-1, K), -1, P0)), D01 = mul(D0, D1),
    lists:sum([begin
                   {R0, I0} = Dot(X, Y), {R1, I1} = mul(Dot(Ec, Y), Dot(Kq, X)), {R2, I2} = mul(Dot(Ec, X), Dot(Kp, Y)),
                   {A, B} = mul(D1, Dot(Xe, Y)), {C, D} = mul(D0, Dot(X, Ye)), {F, G} = mul(D01, {Eq * R0 + R1 + R2, Eq * I0 + I1 + I2}), Re = A + C + F, Im = B + D + G, Re * Re + Im * Im
               end || {X, Xe} <- As, {Y, Ye} <- Bs]).

transverse(J, P, Mc) -> V = real(P), {A, B} = mul(Mc, pq_top_gluon:mink8(V, J)), list_to_tuple([X - A * R + B * I || {X, R, I} <- lists:zip3(tuple_to_list(J), tuple_to_list(V), turned(V))]).
turned({_, _, _, _, _, _, _, _} = V) -> [case J rem 2 of 1 -> 0.0; 0 -> -element(J - 1, V) end || J <- lists:seq(1, 8)].

%%% The two decays with the W on its shell

%% the width in GeV with a photon of more than e_min GeV in the top quark's rest frame, with all masses; ml: the lepton's. real_products: the products of two
%% different propagators of the W lose the part (M G)^2, https://arxiv.org/abs/hep-ph/0703043 says of CompHEP
-spec photons(map()) -> estimate().
photons(O) ->
    #{alpha := Al, mw := W, mz := Z, gw := Gw, mt := Mt, mb := Mb, ml := Ml, qu := Qu, qd := Qd, colours := Nc, e_min := E, real_products := R, points := N, copies := Cp, seed := Seed} =
        maps:merge(#{mb => 4.7, ml => 0.105658369, e_min => 1.0, real_products => false}, input(O)),
    G2 = 4 * ?PI * Al / (1 - W * W / Z / Z), Kind = case R of true -> 4; false -> 0 end, Self = self(),
    Par = [float(X) || X <- [Mt, Mt, Mb, 1.0e-4, Ml, 0, W, Gw, G2 * G2 / 4 * Nc * 4 * ?PI * Al, E, 2 / 3, -1 / 3, Qu, Qd]],
    Pids = [spawn_link(fun() -> _ = rand:seed(exsss, {Seed, J, 7919}), U = [rand:uniform() || _ <- [1, 2, 3, 4, 5]],
                                Self ! {self(), lists:sum([begin {ok, {X, _}} = pq_nif:top_photon_sum({Kind, H}, Par, U, N), X end || H <- [true, false]]) / N} end) || J <- lists:seq(1, Cp)],
    pq_top_gluon:stat([receive {P, X} -> X end || P <- Pids]).

%% the scheme with the Fermi constant gf: {factor of the lowest order, what a W's vertex squared, one of the two in the decay to three fermions, takes from the
%% correction: Delta r in parts of the lowest order}
-spec fermi(map()) -> {float(), float()}.
fermi(O) ->
    #{alpha := A, mw := W, mz := Z, ew := Ew} = input(O), {_, Dr} = pq_ew:delta_r(Ew), {math:sqrt(2) * maps:get(gf, O, 1.16637e-5) * W * W * (1 - W * W / Z / Z) / ?PI / A, A / 4 / ?PI * Dr}.

%% t -> W b, or W -> f f': {lowest order in GeV, correction in parts of it}
-spec decay(top | w, map()) -> {float(), float()}.
decay(Which, O) ->
    I = #{t := T, qu := Qu, qd := Qd, alpha := Al, ew := Ew, m2 := Mq = {N, D}} = input(O), Par = diagrams(I), E = maps:get(cut, O, 1.0e-6), B = N / D,
    #{ze := {_, Ze}, s := {_, Ds}} = pq_ew:counterterms(Ew), Field = fun(M, Q, Is, P) -> element(2, pq_cc_oneloop:field(M, Q, Is, P, {?LA, Ew})) / 2 end, Zw = element(2, pq_cc_oneloop:w_field(?LA, Ew)) / 2,
    {V, Particles} =
        case Which of
            top ->
                {{_, F1}, {_, F2}} = pq_cc_oneloop:top_vertex(1, Par, all), M = math:sqrt(T),
                % F2's interference over the lowest order: - x + (pt.q)(pb.q) over 2 x + 2 (pt.q)(pb.q) - x, x = pt.pb = pb.q = (T - 1) / 2
                {F1 + F2 * (T - 1) / (2 * (T + 2)) + Field(exact(T), 2 / 3, 0.5, 0) + Field(Mq, -1 / 3, -0.5, exact(T)),
                 {[{-2 / 3, M, T}, {1, (T + 1) / 2 / M, 1.0}, {-1 / 3, (T - 1) / 2 / M, B}], [{1, 2, (T + 1) / 2}, {1, 3, (T - 1) / 2}, {2, 3, (T - 1) / 2}]}};
            w ->
                {element(2, pq_cc_oneloop:light_vertex(1, Par, all)) + Field(Mq, Qu, 0.5, 0) + Field(Mq, Qd, -0.5, 0),
                 {[{-1, 1.0, 1.0}, {Qu, 0.5, B}, {-Qd, 0.5, B}], [{1, 2, 0.5}, {1, 3, 0.5}, {2, 3, 0.5}]}}
        end,
    {lowest(Which, I), Al / (4 * ?PI) * (2 * (V + Ze - Ds + Zw) + soft(Particles, E) + emission(Which, I, E))}.

lowest(Which, O) ->
    #{t := T, alpha := Al, mw := W, mz := Z, colours := Nc} = input(O), G2 = 4 * ?PI * Al / (1 - W * W / Z / Z),
    case Which of top -> G2 / (64 * ?PI) * W / (T * math:sqrt(T)) * (T - 1) * (T - 1) * (T + 2); w -> Nc * G2 / (48 * ?PI) * W end.

%% photons above the energy E, relative to the lowest order in units of alpha / (4 pi): the squared amplitude over the photon's energy and the
%% angle of the other two in their rest frame. The W is three polarisation vectors in the place of a current
emission(Which, #{t := T, qu := Qu, qd := Qd, mass := {A, B}}, E0) ->
    Mf = A / B, {M, Ma, Mb} = case Which of top -> {math:sqrt(T), Mf, 1.0}; w -> {1.0, Mf, Mf} end, Hi = (M * M - (Ma + Mb) * (Ma + Mb)) / (2 * M),
    None = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, One = {1.0, 0.0}, D = fun(P) -> inv({pq_top_gluon:dot(P, P) - 1, 0.0}) end, L = math:log(Hi / E0),
    Sum = lists:sum(spread(fun({Xe, We}) ->
        E = E0 * math:exp(L * Xe), K = {E, 0.0, 0.0, E}, R2 = M * M - 2 * M * E, R = math:sqrt(R2), P = kallen(R2, Ma * Ma, Mb * Mb) / (2 * R), Ea = (R2 + Ma * Ma - Mb * Mb) / (2 * R), Eb = R - Ea,
        lists:sum([begin
                       % boost from the rest frame of the two along - k
                       Sn = math:sqrt(max(0.0, 1 - C * C)), Bo = fun({H, X, Z}) -> {((M - E) * H - E * Z) / R, X, 0.0, ((M - E) * Z - E * H) / R} end,
                       Pa = Bo({Ea, P * Sn, P * C}), Pb = Bo({Eb, -P * Sn, -P * C}), P0 = plus(plus(Pa, 1, Pb), 1, K),
                       X = case Which of
                               top ->
                                   Legs = [{in, {M, 0.0, 0.0, 1.0e-30}, M}, {out, Pa, Ma}], [Lt, Lb] = Legs, Q0 = plus(Pb, 1, K), Mc = One,
                                   lists:sum([amplitudes(lists:zip([transverse(J, Q0, Mc) || J <- pq_top_gluon:plain(Lt, Lb)], pq_top_gluon:radiating(Lt, Lb, K, Ep, {0, 0}, {2 / 3, -1 / 3})),
                                                         [{V, None} || V <- vectors(Pb)], {Q0, Pb, K, Ep}, {D(Q0), One}) || Ep <- pq_top_gluon:pols(K)]);
                               w ->
                                   {Ld, Lu} = {{antiout, Pb, Mb}, {out, Pa, Ma}}, Q1 = plus(Pa, 1, Pb),
                                   lists:sum([amplitudes([{V, None} || V <- vectors(P0)], lists:zip([transverse(J, Q1, One) || J <- pq_top_gluon:plain(Ld, Lu)], pq_top_gluon:radiating(Ld, Lu, K, Ep, {0, 0}, {Qd, Qu})),
                                                         {P0, Q1, K, Ep}, {One, D(Q1)}) || Ep <- pq_top_gluon:pols(K)])
                           end,
                       We * Wc * L * E * E * P / R * X
                   end || {C, Wc} <- angles(P / Ea, P / Eb)])
    % a logarithm at the upper end
    end, [{1 - Y * Y * Y * Y, 4 * Y * Y * Y * Wy} || {Y, Wy} <- gauss(32)])),
    % the lowest order's squared amplitude, without couplings as above, and its momentum over m
    {M0, P2} = case Which of
                   top -> P3 = (T - 1) / (2 * M), Pb0 = {P3, 0.0, 0.0, -P3}, Pw = {M - P3, 0.0, 0.0, P3},
                          {lists:sum([square(pq_top_gluon:mink8(J, V)) || J <- pq_top_gluon:plain({in, {M, 0.0, 0.0, 1.0e-30}, M}, {out, Pb0, 1.0e-9}), V <- vectors(Pw)]), P3 / M};
                   w -> {lists:sum([square(pq_top_gluon:mink8(J, V)) || J <- pq_top_gluon:plain({antiout, {0.5, 0.0, 0.0, -0.5}, 1.0e-9}, {out, {0.5, 0.0, 0.0, 0.5}, 1.0e-9}), V <- vectors({1.0, 0.0, 0.0, 0.0})]), 0.5}
               end,
    4 * Sum / 2 / (M0 * P2).

%% cos from -1 to 1, evenly in the logarithms along both particles of velocities Va and - Vb
angles(Va, Vb) ->
    One = fun(V, Sg) -> Lo = (1 - V) / V, L = math:log((1 + Lo) / Lo), [{Sg * (1 + Lo - Lo * math:exp(L * X)), W * L * Lo * math:exp(L * X)} || {X, W} <- gauss(16)] end, One(Va, 1) ++ One(Vb, -1).

%% three polarisations of a W along its momentum P, as currents
vectors({_, X, Y, Z}) when X == 0, Y == 0, Z == 0 -> [real(V) || V <- [{0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 1.0}]];
vectors({E, X, Y, Z}) ->
    P = math:sqrt(X * X + Y * Y + Z * Z), M = math:sqrt(E * E - P * P), [real({P / M, E * X / P / M, E * Y / P / M, E * Z / P / M}) | [real(V) || V <- pq_top_gluon:pols({P, X, Y, Z})]].

%%% The W's width in the logarithms

%% factor of log|S - 1| at S = 1 and U = Y (T - 1): 2 / pi int dOmega w^2 J_1.J_2 with the currents J_1 of t -> W b and J_2 of W -> f f',
%% in the W's rest frame
-spec resonance(float(), map()) -> float().
resonance(Y, O) ->
    #{t := T, qu := Qu, qd := Qd} = input(O), U = Y * (T - 1),
    % the pair along +-z; pt.pf = (T - U) / 2 with energies (T + 1) / 2 and 1 / 2
    Et = (T + 1) / 2, Pt = (T - 1) / 2, Ct = (Et - (T - U)) / Pt, St = math:sqrt(max(0.0, 1 - Ct * Ct)), Nf = maps:get(directions, O, 100),
    Top = {Et, Pt * St, 0.0, Pt * Ct}, B = {Pt, Pt * St, 0.0, Pt * Ct}, W = {1.0, 0.0, 0.0, 0.0}, Fu = {0.5, 0.0, 0.0, 0.5}, Fd = {0.5, 0.0, 0.0, -0.5},
    % the current J_1 is singular along b only as an integrable pole: polar axis along b
    Rot = fun({E, X, _, Z}) -> {E, X * Ct - Z * St, 0.0, X * St + Z * Ct} end, [Top1, B1, Fu1, Fd1] = [Rot(P) || P <- [Top, B, Fu, Fd]],
    J = fun(L, K) -> lists:foldl(fun({Q, P}, A) -> plus(A, Q / pq_top_gluon:dot(P, K), P) end, {0.0, 0.0, 0.0, 0.0}, L) end,
    2 / ?PI * lists:sum([begin
                             S = math:sqrt(max(0.0, 1 - C * C)), K = {1.0, S * math:cos(Ph), S * math:sin(Ph), C},
                             Wc * Wp * pq_top_gluon:dot(J([{-2 / 3, Top1}, {-1 / 3, B1}, {1, W}], K), J([{-1, W}, {Qu, Fu1}, {-Qd, Fd1}], K))
                         end || {X, Wx} <- gauss(Nf), {C, Wc} <- [{1 - 2 * X, 2 * Wx}], F <- lists:seq(1, 2 * Nf), {Ph, Wp} <- [{(F - 0.5) * ?PI / Nf, ?PI / Nf}]]).

%% its average over the pair's angle
-spec log_coefficient(map()) -> float().
log_coefficient(O) ->
    #{t := T} = input(O), L = [{W * (1 - Y) * (1 + Y * (T - 1)), Y} || {Y, W} <- gauss(12)], lists:sum(spread(fun({W, Y}) -> W * resonance(Y, O) end, L)) / lists:sum([W || {W, _} <- L]).

%% what the width G / N in the logarithm adds to the correction, in parts of the lowest order
-spec log_shift(number(), map()) -> float().
log_shift(N, O) -> unit(O) * log_coefficient(O) * math:log(1 + 1 / N).

%%% Approximations

%% the product of the two decays over the W's width, GeV; its corrections multiplied and added; and the same with the W's width in the
%% place of the photon's mass, G -> 0: each decay then has alpha / pi less
-spec cascade(map()) -> #{atom() => float() | {float(), float()}}.
cascade(O) ->
    #{gw := G, alpha := A} = input(O), {T, Dt} = decay(top, O), {W, Dw} = decay(w, O), X = A / ?PI, F = fun(P, Q) -> (1 + P) * (1 + Q) - 1 end,
    #{top => {T, Dt}, w => {W, Dw}, born => T * W / G, product => F(Dt, Dw), sum => Dt + Dw, complex_mass => {Dt - X, Dw - X}, complex_mass_product => F(Dt - X, Dw - X)}.

%% lowest order of the pole approximation, GeV: the product of the two decays at the virtuality S over the total width G, averaged over
%% S with the weight M G / N / ((S - M^2)^2 + (M G / N)^2) in the allowed region. The decay itself has the weight sqrt(S) in the place of M
-spec pole_born(number(), map()) -> float().
pole_born(N, O) ->
    #{g := G1, gw := G, t := T} = input(O), X = G1 / N, {A, B} = {lowest(top, O), lowest(w, O)}, {Lo, Hi} = {math:atan(-1 / X), math:atan((T - 1) / X)},
    % evenly in the angle of the Breit-Wigner factor; below S = 1/4 evenly in sqrt(S), as the product goes like 1 / sqrt(S) there
    F = fun(S) -> (T - S) * (T - S) * (T + 2 * S) / ((T - 1) * (T - 1) * (T + 2) * math:sqrt(S)) end, Mid = math:atan(-0.75 / X), Ps = [Mid + (Hi - Mid) * K / 40 || K <- lists:seq(0, 40)],
    I = lists:sum([W * 2 * Y * X / ((Y * Y - 1) * (Y * Y - 1) + X * X) * F(Y * Y) / 2 || {Z, W} <- gauss(32), Y <- [Z / 2]])
        + lists:sum([W * (P1 - P0) * F(1 + X * math:tan(P0 + (P1 - P0) * Z)) || {P0, P1} <- lists:zip(lists:droplast(Ps), tl(Ps)), {Z, W} <- gauss(16)]),
    A * B / G * I / (Hi - Lo).

%%% Helpers

%% F of every element, on all schedulers
-spec spread(fun((A) -> B), [A]) -> [B].
spread(F, L) -> spread(F, L, erlang:system_info(schedulers_online), self(), [], []).
spread(_, [], _, _, [], R) -> [X || {_, X} <- lists:sort(R)];
spread(F, [X | T], N, Me, Run, R) when length(Run) < N -> I = erlang:unique_integer([monotonic]), spawn_link(fun() -> Me ! {?MODULE, I, F(X)} end), spread(F, T, N, Me, [I | Run], R);
spread(F, L, N, Me, Run, R) -> receive {?MODULE, I, X} -> spread(F, L, N, Me, lists:delete(I, Run), [{I, X} | R]) end.

gauss(N) -> [{(1 + X) / 2, W / 2} || {X, W} <- pq_top_gluon:legendre(N)].
kallen(A, B, C) -> math:sqrt(max(0.0, (A - B - C) * (A - B - C) - 4 * B * C)).
exact(X) -> {N, D} = float_ratio(X), {N, D}.
float_ratio(X) -> <<Sg:1, E:11, M:52>> = <<(float(X)):64/float>>, F = (M + (1 bsl 52)) * (1 - 2 * Sg), K = E - 1075, if E =:= 0 -> {0, 1}; K >= 0 -> {F bsl K, 1}; true -> {F, 1 bsl -K} end.
plus({A, B, C, D}, K, {E, F, G, H}) -> {A + K * E, B + K * F, C + K * G, D + K * H}.
scale(K, {A, B, C, D}) -> {K * A, K * B, K * C, K * D}.
real({A, B, C, D}) -> {A, 0.0, B, 0.0, C, 0.0, D, 0.0}.
mul({A, B}, {C, D}) -> {A * C - B * D, A * D + B * C}.
inv({A, B}) -> N = A * A + B * B, {A / N, -B / N}.
square({A, B}) -> A * A + B * B.
