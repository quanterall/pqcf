%% The top quark's decay t -> b W* -> b f f' and its production q q' -> W* -> t b with first-order QCD corrections, with the masses of all
%% quarks and with or without a width in the top quark's propagator next to the gluon.
%%
%% The gluon couples to the line of top and bottom or to the other line; colour forbids the interference. So
%%   Gamma = int dq^2 / |q^2 - M^2 + i M G|^2 (q^2 / pi) Gamma(t -> b W*(q^2)) (1 + d_top) Gamma(W*(q^2) -> f f') / q (1 + d_light).
%%
%% virtual/3: on-shell quarks, gluon mass lambda. With K = x pt + y pb, A = pb - K, B = pt - K, D = K^2, the vertex gamma^mu becomes
%%   (as CF / 4 pi) int dx dy [2 (- log D - 2) gamma^mu - N0 / D],  N0 = - 2 B gamma^mu A + 4 mt A^mu + 4 mb B^mu - 2 mt mb gamma^mu,
%% and each quark's field - (as CF / 4 pi) (- log m^2 + 4 + 2 log(lambda^2 / m^2)) / 2; the poles cancel. The axial current is the vector
%% one with - mb for mb. x = r u, y = r (1 - u): K^2 = r^2 M(u), the integral over r in closed form, that over u by Gauss-Legendre.
%% With a width GT: K^2 - i r u mt GT in the infrared divergent term, and width_log/2 in the top quark's field.
%%
%% soft/4: gluons below the energy E in the top quark's rest frame,
%%   - (as CF / 4 pi^2) int d^3k / w [mt^2 / (pt.k)^2 + mb^2 / (pb.k)^2 - 2 pt.pb / (pt.k pb.k)];
%% with a width only the term of the bottom quark is left: the cut must be so small that 2 pt.k is much smaller than mt GT.
%%
%% hard: a Monte Carlo loop with the squared helicity amplitudes, in Rust (native/pq_nif/src/topline.rs). With a width the sum over the
%% gluon's polarisations is - g_mu nu, since the current is not conserved then and the result depends on the gauge.
-module(pq_top_gluon).
-export([width/1, born/1, fold/2, delta_top/3, delta_light/3, hard/2, nodes_u/0, legendre/1, decay/5, radiating/6, plain/2, mink8/2, pols/1, dot/2, stat/1, step/1, cross/1, born_cross/1, exchange/1, exchange_parts/1, born_exchange/1, light_line/1, delta_final/1, delta_final/3]).

-define(PI, 3.141592653589793).
-define(GEV2_PB, 3.8937937e8).
-type estimate() :: {float(), float()}.

%% The input of https://arxiv.org/abs/1110.3622
input(O) ->
    D = #{alpha => 1 / 137.035999, alpha_s => 0.107, mw => 80.403, mz => 91.1876, gw => 2.141, gt => 0.0, mt => 174.2, mb => 4.7, m1 => 0.0, m2 => 0.10565837,
          colours => 1, cut => 1.0e-2, compound => false, final => massless, points => 200000, copies => 8, seed => 1},
    M = maps:merge(D, O), #{mw := W, mz := Z} = M,
    maps:merge(#{sw2 => 1 - W * W / Z / Z}, M).

%% d Gamma / dq^2 of the lowest order; f the factor for each q^2
integrate(#{mw := Mw, gw := Gw, mt := Mt, mb := Mb, m1 := M1, m2 := M2, alpha := Al, sw2 := Sw2, colours := Nc}, F) ->
    Mg = Mw * Gw, W2 = Mw * Mw, G2 = 4 * ?PI * Al / Sw2, Lo = (M1 + M2) * (M1 + M2), Hi = (Mt - Mb) * (Mt - Mb),
    Lim = [Lo, W2 - 20 * Mg, W2 - 3 * Mg, W2 + 3 * Mg, W2 + 20 * Mg, Hi], At = fun(S) -> math:atan((S - W2) / Mg) end,
    lists:sum([begin
                   Q2 = W2 + Mg * math:tan(T), Kt = kallen(Mt * Mt, Mb * Mb, Q2), Kl = kallen(Q2, M1 * M1, M2 * M2),
                   % both tensors, - g + q q / q^2, traces 2 and the light pair's helicity suppression to first order in m^2 / q^2
                   Top = G2 / 4 * (Mt * Mt + Mb * Mb - 2 * Q2 + (Mt * Mt - Mb * Mb) * (Mt * Mt - Mb * Mb) / Q2) * Kt / (16 * ?PI * Mt * Mt * Mt),
                   Pair = Nc * G2 / (48 * ?PI) * Kl / Q2 * (1 - (M1 * M1 + M2 * M2) / (2 * Q2)),
                   W * Top * Pair * Q2 / ?PI / Mg * F(Q2)
               end || {A, B} <- lists:zip(lists:droplast(Lim), tl(Lim)), {T, W} <- gauss(At(A), At(B))]).

%% {lowest order, first order, correction in parts of the lowest order with its error}, GeV. The option pair => inclusive (default) takes
%% as / pi for the correction of a pair of quarks, the value without their masses; explicit calculates it with a cut in the pair's frame
-spec width(map()) -> #{born := float(), one_loop := estimate(), delta := estimate()}.
width(O) ->
    #{alpha_s := As, colours := Nc, mt := Mt, mb := Mb, gt := Gt, cut := E, m1 := M1, m2 := M2} = input(O), B = born(O), K = As * 4 / 3 / ?PI,
    V = K * fold(O, fun(Q2) -> delta_top({Mt, Mb, Gt}, Q2, E) end), {H, D} = hard(top, O#{compound => false}),
    {L, Dl} = case {Nc, maps:get(pair, O, inclusive)} of
                  {1, _} -> {0.0, 0.0};
                  {_, inclusive} -> {As / ?PI * B, 0.0};
                  _ -> {Hl, X} = hard(light, O#{compound => true}), {Hl + K * fold(O, fun(Q2) -> delta_light(Q2, {M1, M2}, E) end), X}
              end,
    F = V + H + L, Df = math:sqrt(D * D + Dl * Dl), #{born => B, one_loop => {B + F, Df}, delta => {F / B, Df / B}}.

%% a pair of quarks of small masses from q^2, virtual and soft part, gluons below E in its rest frame, in units of as CF / pi
-spec delta_light(float(), {float(), float()}, float()) -> float().
delta_light(Q2, {M1, M2}, E) ->
    L = math:log(Q2 / M1 / M2), 2 * (L - 1) * math:log(2 * E / math:sqrt(Q2)) + 1.5 * L - 2 + ?PI * ?PI / 3.

-spec born(map()) -> float().
born(O) -> fold(O, fun(_) -> 1.0 end).
-spec fold(map(), fun((float()) -> float())) -> float().
fold(O, F) -> integrate(input(O), F).

%% virtual and soft part for the energy cut E, in units of as CF / pi
-spec delta_top({float(), float(), float()}, float(), float()) -> float().
delta_top({Mt, Mb, Gt}, Q2, E) -> virtual({Mt, Mb, Gt}, Q2, 1.0) + soft({Mt, Mb, Gt}, Q2, E, 1.0).

virtual({Mt, Mb, Gt}, Q2, La2) ->
    P = (Mt * Mt + Mb * Mb - Q2) / 2, Z = fun(M, R) -> -(-math:log(M * M) + 4 + 2 * R) / 2 end,
    Rt = case Gt > 0 of true -> width_log(Mt, Gt); false -> math:log(La2 / Mt / Mt) end, Zs = Z(Mt, Rt) + Z(Mb, math:log(La2 / Mb / Mb)),
    One = fun(B) ->
        % coefficients of gamma, pt, pb
        [G, Ct, Cb] = lists:foldl(fun({U, W}, Acc) -> [X + W * Y || {X, Y} <- lists:zip(Acc, vertex({Mt, B, Gt}, P, U, La2))] end, [0.0, 0.0, 0.0], nodes_u()),
        {T0, Tt, Tb} = traces(Mt, B, P, Q2), {T0, (G + Zs) * T0 + Ct * Tt + Cb * Tb}
    end,
    {A0, A1} = One(Mb), {B0, B1} = One(-Mb),
    2 * (A1 + B1) / (A0 + B0) / 4.

%% log(lambda^2 / mt^2) of the top quark's field replaced. The derivative int_0^1 dx (1 - x) x / (x^2 + (GT / mt)^2) = - log(GT / mt) - 1 would
%% give 2 log(GT / mt), and a correction that for GT -> 0 is lower by as CF / pi than the one for GT = 0. The paper prints it
%% without the 1, and with that the limit is right; so here
width_log(Mt, Gt) -> 2 * math:log(Gt / Mt) - 2.

%% nodes for u from 0 to 1, evenly in log(u / (1 - u)): the integrands have steps where M(u) changes from one light mass to the scale, at
%% any place between; panels as wide as 24 there gave the soft part an error of 6e-4
nodes_u() ->
    [{1 / (1 + math:exp(-T)), W / (2 + math:exp(T) + math:exp(-T))} || J <- lists:seq(-10, 9), {T, W} <- gauss(4.0 * J, 4.0 * J + 4)].

%% the integrand in u after r: with K^2 = r^2 M, int r dr (1, r, r^2) / (r^2 M) = (L, 1, 1/2) / M
vertex({Mt, Mb, Gt}, P, U, La2) ->
    V = 1 - U, M = U * U * Mt * Mt + V * V * Mb * Mb + 2 * U * V * P,
    L = case Gt > 0 of
            true -> X = U * Mt * Gt, math:log((M * M + X * X) / (X * X)) / 2;
            false -> math:log(M / La2) / 2
        end,
    % N0 = N00 + r N01 + r^2 N02, each as {gamma, pt, pb}; B g A = (1-x)(1-y) R - x mt (1-x) S - y mb (1-y) T + x y mt mb g
    R = {-(2 * P + Mt * Mb), 2 * Mb, 2 * Mt}, S = {-Mt, 2.0, 0.0}, T = {-Mb, 0.0, 2.0}, G = {1.0, 0.0, 0.0}, Pt = {0.0, 1.0, 0.0}, Pb = {0.0, 0.0, 1.0},
    N00 = comb([{-2, R}, {4 * Mt, Pb}, {4 * Mb, Pt}, {-2 * Mt * Mb, G}]),
    N01 = comb([{2, R}, {2 * U * Mt, S}, {2 * V * Mb, T}, {-4 * Mt * V, Pb}, {-4 * Mt * U, Pt}, {-4 * Mb * U, Pt}, {-4 * Mb * V, Pb}]),
    N02 = comb([{-2 * U * V, R}, {-2 * U * U * Mt, S}, {-2 * V * V * Mb, T}, {-2 * U * V * Mt * Mb, G}]),
    {A, B, C} = comb([{-L / M, N00}, {-1 / M, N01}, {-1 / (2 * M), N02}]),
    % int r dr 2 (- log(r^2 M) - 2) = - log M + 1 - 2
    [A - math:log(M) - 1, B, C].
comb(L) -> lists:foldl(fun({K, {A, B, C}}, {X, Y, Z}) -> {X + K * A, Y + K * B, Z + K * C} end, {0.0, 0.0, 0.0}, L).

%% Tr[(pb + mb) (gamma^mu, pt^mu, pb^mu) (pt + mt) gamma^nu] (- g + q q / q^2) / 4
traces(Mt, Mb, P, Q2) ->
    Tq = Mt * Mt - P, Bq = P - Mb * Mb, C = fun(XY, Xq, Yq) -> -XY + Xq * Yq / Q2 end, Y = P - Mt * Mb,
    {2 * C(P, Bq, Tq) + 3 * Y, Mb * C(Mt * Mt, Tq, Tq) + Mt * C(P, Tq, Bq), Mb * C(P, Bq, Tq) + Mt * C(Mb * Mb, Bq, Bq)}.

soft({Mt, Mb, Gt}, Q2, E, La2) ->
    P = (Mt * Mt + Mb * Mb - Q2) / 2, Eb = P / Mt, L = math:log(4 * E * E / La2),
    I = fun(En, M2) -> eikonal(En, M2, L) end,
    Ib = Mb * Mb * I(Eb, Mb * Mb),
    Sum = case Gt > 0 of
              true -> Ib;
              false ->
                  Itb = lists:sum([begin V = 1 - U, W * I(U * Mt + V * Eb, U * U * Mt * Mt + V * V * Mb * Mb + 2 * U * V * P) end || {U, W} <- nodes_u()]),
                  Mt * Mt * I(Mt, Mt * Mt) + Ib - 2 * P * Itb
          end,
    -Sum / 2.

%%% Production q q' -> W* -> t b at sqrt(s) = rs

%% #{born, initial, final, delta, msbar, error}: the lowest order in pb and the corrections in parts of it, the error of a Monte Carlo part. initial has the logarithms of the
%% quarks' masses m1, m2, which are small; msbar instead those of the scale mu_f (default the W's mass)
-spec cross(map()) -> #{atom() => float()}.
cross(O) ->
    I = #{rs := Rs, m1 := M1, m2 := M2, mt := Mt, mb := Mb, alpha_s := As, mw := Mw} = input(O), S = Rs * Rs, K = As * 4 / 3 / ?PI, B = sigma(I, S),
    L = math:log(S / M1 / M2), Lf = 2 * math:log(Rs / maps:get(mu_f, I, Mw)), Zm = (Mt + Mb) * (Mt + Mb) / S, A = math:log(1 - Zm),
    % (1 + z^2) sigma(z s) / sigma(s) - 2 over 1 - z, in log(1 - z) down to z = 1/2 or the threshold, and in log z below
    R = fun(Z) -> (1 + Z * Z) * sigma(I, Z * S) / B - 2 end, Zc = max(0.5, Zm), Hi = math:log(1 - Zc),
    Int = fun(F) ->
                  lists:sum([W * R(1 - math:exp(T)) * F(T) || N <- lists:seq(0, 11), {T, W} <- gauss(Hi - 3 * (N + 1), Hi - 3 * N)])
                  + case Zc > Zm of
                        false -> 0.0;
                        true -> H = math:log(Zc / Zm) / 8, lists:sum([W * Z / (1 - Z) * R(Z) * F(math:log(1 - Z)) || N <- lists:seq(0, 7), {T, W} <- gauss(N * H, (N + 1) * H), Z <- [Zm * math:exp(T)]])
                    end
          end,
    Pi23 = ?PI * ?PI / 3, Ini = (L - 1) * Int(fun(_) -> 1.0 end) + 2 * (L - 1) * A + 1.5 * L - 2 + Pi23,
    Ms = Int(fun(T) -> Lf + 2 * T end) + 2 * (Lf * A + A * A) + 1.5 * Lf + Pi23 - 4, {Fin, Err} = final(I, B),
    #{born => B, initial => K * Ini, final => K * Fin, delta => K * (Ini + Fin), msbar => K * (Ms + Fin), error => K * Err}.

%% the lowest order in pb
born_cross(O) -> #{rs := Rs} = I = input(O), sigma(I, Rs * Rs).
sigma(#{mt := Mt, mb := Mb, mw := Mw, gw := Gw, alpha := Al, sw2 := Sw2}, S) ->
    G2 = 4 * ?PI * Al / Sw2, X = S - Mw * Mw, Y = Mw * Gw, D = Mt * Mt - Mb * Mb,
    case S =< (Mt + Mb) * (Mt + Mb) of
        true -> 0.0;
        false -> ?GEV2_PB * G2 * G2 / (384 * ?PI) / (X * X + Y * Y) * kallen(S, Mt * Mt, Mb * Mb) / S * (2 * S - Mt * Mt - Mb * Mb - D * D / S)
    end.

%%% Production by exchange of a W: process => bu (b u -> t d) or bd (b antid -> t antiu)

%% #{born, delta, error, msbar}: pb and parts of the lowest order. msbar subtracts the logarithms of the masses of both incoming quarks
%% at the scale mu_f (default the W's mass)
-spec exchange(map()) -> #{atom() => float()}.
exchange(O) ->
    #{alpha_s := As} = I = input(O), #{born := B, light := L, heavy := H, subtraction := Sub} = exchange_parts(O), K = As * 4 / 3 / ?PI,
    {X, Dx} = hard(light, I), {Y, Dy} = hard(top, I), D = K * (L + H) + (X + Y) / B,
    #{born => B, delta => D, error => math:sqrt(Dx * Dx + Dy * Dy) / B, msbar => D + K * Sub}.

%% the lowest order, and in units of as CF / pi of it the virtual and soft parts of both lines and the subtraction
-spec exchange_parts(map()) -> #{atom() => float()}.
exchange_parts(O) ->
    #{rs := Rs, process := Pr, m1 := M1, m2 := M2, mt := Mt, mb := Mb, mw := Mw, cut := E, gt := Gt} = I = input(O), S = Rs * Rs,
    {Ma, Mc} = case Pr of bu -> {M1, M2}; bd -> {M2, M1} end, {_, P, _} = N = exchange_kinematics(I, S),
    {B, L, H} = lists:foldl(fun({C, W}, {B0, L0, H0}) ->
                                    {T, F, V} = exchange_point(I, N, C),
                                    Li = light_form(-T, {Ma, Mc}) + eikonal_line({Rs / 2, Rs / 2 * (1 - Mt * Mt / S)}, {Ma, Mc}, (Ma * Ma + Mc * Mc - T) / 2, E),
                                    Pp = (Mt * Mt + Mb * Mb - T) / 2, Et = (S + Mt * Mt) / (2 * Rs), Eb = (S + Mb * Mb) / (2 * Rs),
                                    He = V / F + case Gt > 0 of true -> -Mb * Mb * eikonal(Eb, Mb * Mb, math:log(4 * E * E)) / 2; false -> eikonal_line({Eb, Et}, {Mb, Mt}, Pp, E) end,
                                    {B0 + W * F, L0 + W * F * Li, H0 + W * F * He}
                            end, {0.0, 0.0, 0.0}, pole_nodes(I, N)),
    Tot = fun(S1) -> exchange_born(I, S1) end, Zm = Mt * Mt / S, B1 = Tot(S), A = math:log(1 - Zm), Mu = maps:get(mu_f, I, Mw), Lm = math:log(Mu * Mu / Ma / Ma) / 2 + math:log(Mu * Mu / Mb / Mb) / 2,
    R = fun(Z) -> (1 + Z * Z) * Tot(Z * S) / B1 - 2 end,
    % D(z) = [(1 + z^2) / (1 - z) (log(mu^2 / m^2) - 1 - 2 log(1 - z))]_+
    G = fun(T) -> Lm - 1 - 2 * T end,
    Conv = lists:sum([W * R(1 - math:exp(T)) * G(T) || J <- lists:seq(0, 15), {T, W} <- gauss(A - 2 * (J + 1), A - 2 * J)]) + 2 * ((Lm - 1) * A - A * A),
    % minus the integral over all z of the same with (1 + z^2): 2 log terms at the lower end 0
    Plus = -1.5 * (Lm - 1) - 3.5,
    #{born => P * B, light => L / B, heavy => H / B, subtraction => -(Conv - Plus)}.

%% Another way to the light quarks' line for mb = 0, without Monte Carlo and without light masses: the coefficient functions C2, CL, C3 of
%% deep inelastic scattering in the MS-bar scheme at mu_f, the heavy line in the lepton's place. The correction in units of as CF / pi.
%%   d sigma ~ dQ^2 / (Q^2 + M^2)^2 dz / z [C1 (nu A) + 2 z C2 B -+ 2 C3 C],  nu = p.q = Q^2 / (2 z),  C1 = C2 - 2 z CF, C3 = C2 - (1 + z) CF
-spec light_line(map()) -> float().
light_line(O) ->
    #{rs := Rs, process := Pr, mt := Mt, mw := Mw} = I = input(O), S = Rs * Rs, T2 = Mt * Mt, M2 = Mw * Mw, Mu = maps:get(mu_f, I, Mw), Sg = case Pr of bu -> 1; bd -> -1 end,
    T = fun(Q2, Z, C1, C2, C3) ->
                Nu = Q2 / 2 / Z, Kq = -(Q2 + T2) / 2, K1q = (Q2 - T2) / 2, Kp = S / 2, K1p = S / 2 - Nu, Kk = (Q2 + T2) / 2,
                A = Kk - 2 * Kq * K1q / Q2, B = 2 * (Kp + Kq * Nu / Q2) * (K1p + K1q * Nu / Q2) - Nu * Nu / Q2 * Kk,
                Nu * C1 * A + 2 * Z * C2 * B + 2 * Sg * C3 * (Kp * K1q - Kq * K1p)
        end,
    Int = fun(Z, F) ->
                  case Z * S - T2 of
                      Q when Q =< 0 -> 0.0;
                      Q -> H = math:log((M2 + Q) / M2),
                           lists:sum([begin D = M2 * math:exp(H * V * V), Q2 = max(D - M2, 1.0e-12), W * 2 * V * H / D / Z * F(Q2) end || {V, W} <- gauss(0.0, 0.5) ++ gauss(0.5, 1.0)])
                  end
          end,
    Lq = fun(Q2) -> math:log(Q2 / Mu / Mu) end, Zm = T2 / S, Al = math:log(1 - Zm),
    % 1 / (1 - z) [2 log(1 - z) - 3/2 + 2 log(Q^2 / mu^2)]_+ and the rest
    Plus = fun(Z, L) -> Int(Z, fun(Q2) -> (2 * L - 1.5 + 2 * Lq(Q2)) * T(Q2, Z, 1, 1, 1) end) end,
    F = fun(Z, L) ->
                Plus(Z, L) - Plus(1.0, L) + (1 - Z) * Int(Z, fun(Q2) -> C = -(1 + Z) * L - (1 + Z * Z) / (1 - Z) * math:log(Z) + 3 + 2 * Z - (1 + Z) * Lq(Q2), T(Q2, Z, C - 2 * Z, C, C - 1 - Z) end)
        end,
    Zc = max(0.5, Zm), Hi = math:log(1 - Zc), H = math:log(Zc / Zm) / 6,
    Sum = lists:sum([W * F(1 - math:exp(X), X) || J <- lists:seq(0, 7), {X, W} <- gauss(Hi - 4 * (J + 1), Hi - 4 * J)])
        + lists:sum([W * Z / (1 - Z) * F(Z, math:log(1 - Z)) || Zc > Zm, J <- lists:seq(0, 5), {X, W} <- gauss(J * H, (J + 1) * H), Z <- [Zm * math:exp(X)]])
        + Int(1.0, fun(Q2) -> (Al * Al + (2 * Lq(Q2) - 1.5) * Al - ?PI * ?PI / 3 - 4.5 + 1.5 * Lq(Q2)) * T(Q2, 1.0, 1, 1, 1) end),
    Sum / Int(1.0, fun(Q2) -> T(Q2, 1.0, 1, 1, 1) end) / 2.

%% the lowest order in pb
-spec born_exchange(map()) -> float().
born_exchange(O) -> #{rs := Rs} = I = input(O), exchange_born(I, Rs * Rs).
exchange_born(I, S) -> case exchange_kinematics(I, S) of none -> 0.0; {_, P, _} = N -> P * lists:sum([W * element(2, exchange_tree(I, N, C)) || {C, W} <- pole_nodes(I, N)]) end.

%% massless light quarks: {{energies and momenta}, factor for pb, S}
exchange_kinematics(#{mt := Mt, mb := Mb, alpha := Al, sw2 := Sw2}, S) ->
    case S =< Mt * Mt of
        true -> none;
        false -> Rs = math:sqrt(S), G2 = 4 * ?PI * Al / Sw2, Pi = (S - Mb * Mb) / (2 * Rs), Po = (S - Mt * Mt) / (2 * Rs),
                 {{Rs, Pi, Po}, ?GEV2_PB * G2 * G2 / 4 / (4 * Rs * Pi) / 4 * Po / (8 * ?PI * Rs), S}
    end.
%% in V with log(1 - t / M^2) = H V^4: the virtual part has log(-t)^2, which plain Gauss nodes near t = 0 miss by 4e-3
pole_nodes(#{mw := Mw}, {{_, Pi, Po}, _, _}) ->
    Y = 2 * Pi * Po, M2 = Mw * Mw, H = math:log((M2 + 2 * Y) / M2),
    [begin D = M2 * math:exp(H * V * V * V * V), {1 - (D - M2) / Y, 4 * V * V * V * H * W / (D * Y)} end || J <- [0, 1, 2, 3], {V, W} <- gauss(J / 4, (J + 1) / 4)].

momenta(#{mt := Mt, mb := Mb}, {{_, Pi, Po}, _, _}, C) ->
    Si = math:sqrt(max(0.0, 1 - C * C)), {{math:sqrt(Pi * Pi + Mb * Mb), 0.0, 0.0, Pi}, {Pi, 0.0, 0.0, -Pi}, {math:sqrt(Po * Po + Mt * Mt), Po * Si, 0.0, Po * C}, {Po, -Po * Si, 0.0, -Po * C}}.

%% {t, sum over spins of the lowest order without couplings and propagator}: (g/sqrt 2)^4 |t [g_mu P_L] b  q' [g^mu P_L] q|^2 = 16 (pt.q')(pb.q) or crossed
exchange_tree(#{process := Pr} = I, N, C) ->
    {B, A, T, Q} = momenta(I, N, C), {{_, Pi, Po}, _, _} = N, {-2 * Pi * Po * (1 - C), 16 * case Pr of bu -> dot(B, A) * dot(T, Q); bd -> dot(B, Q) * dot(T, A) end}.

%% and its virtual correction of the heavy line for lambda = 1, in units of as CF / pi
exchange_point(#{mt := Mt, mb := Mb, gt := Gt, process := Pr} = I, N, C) ->
    {T, F} = exchange_tree(I, N, C), {B, A, Tp, Q} = momenta(I, N, C), P = (Mt * Mt + Mb * Mb - T) / 2,
    Co = fun(M) -> lists:foldl(fun({U, W}, Acc) -> [X + W * Y || {X, Y} <- lists:zip(Acc, vertex({Mt, M, Gt}, P, U, 1.0))] end, [0.0, 0.0, 0.0], nodes_u()) end,
    [Gv, Tv, Bv] = Co(Mb), [Ga, Ta, Ba] = Co(-Mb), Lt = case Gt > 0 of true -> width_log(Mt, Gt); false -> -2 * math:log(Mt) end,
    Zs = (2 * math:log(Mt) - 4 - 2 * Lt) / 2 + (2 * math:log(Mb) - 4 + 4 * math:log(Mb)) / 2,
    {X1, X2} = case Pr of bu -> {{in, A, 0.0}, {out, Q, 0.0}}; bd -> {{antiout, Q, 0.0}, {antiin, A, 0.0}} end,
    Sum = lists:sum([begin
                         {J, _} = pq_ee_four:current(sp(X2, H2), sp(X1, H1)), Ut = pq_ee_four:spinor(out, Tp, Mt, H3), Ub = pq_ee_four:spinor(in, B, Mb, H4),
                         {L, R} = pq_ee_four:current(Ut, Ub), {Lr, Li} = mink8(L, J), {Rr, Ri} = mink8(R, J),
                         % scalar products of the light current with pt, pb and the scalar densities of both chiralities
                         {Tr, Ti} = with(Tp, J), {Br, Bi} = with(B, J), {{Slr, Sli}, {Srr, Sri}} = scalars(Ut, Ub),
                         % V: (L + R), axial (R - L); (V - A) / 2
                         Vc = fun(X, Y) -> cs(0.5, cadd(cs(Gv + Zs, cadd(X, Y)), cs(-(Ga + Zs), csub(Y, X)))) end,
                         Sc = cadd(cs(0.5, cmul(cadd({Slr, Sli}, {Srr, Sri}), cadd(cs(Tv, {Tr, Ti}), cs(Bv, {Br, Bi})))),
                                   cs(-0.5, cmul(csub({Srr, Sri}, {Slr, Sli}), cadd(cs(Ta, {Tr, Ti}), cs(Ba, {Br, Bi}))))),
                         {Mr, Mi} = cadd(Vc({Lr, Li}, {Rr, Ri}), Sc), Lr * Mr + Li * Mi
                     end || H1 <- [-1, 1], H2 <- [-1, 1], H3 <- [-1, 1], H4 <- [-1, 1]]),
    {T, F, Sum / 2}.

with({T, X, Y, Z}, {T0, T1, X0, X1, Y0, Y1, Z0, Z1}) -> {T * T0 - X * X0 - Y * Y0 - Z * Z0, T * T1 - X * X1 - Y * Y1 - Z * Z1}.
%% t-bar (1 -+ g5) / 2 b
scalars({A1, B1, A2, B2, A3, B3, A4, B4}, {C1, D1, C2, D2, C3, D3, C4, D4}) ->
    {{A3 * C1 + B3 * D1 + A4 * C2 + B4 * D2, A3 * D1 - B3 * C1 + A4 * D2 - B4 * C2}, {A1 * C3 + B1 * D3 + A2 * C4 + B2 * D4, A1 * D3 - B1 * C3 + A2 * D4 - B2 * C4}}.

%% the form factor of light quarks at q^2 = - Q2 for lambda = 1, small masses, in units of as CF / pi of the rate
light_form(Q2, {M1, M2}) ->
    F = fun(M) -> L = math:log(Q2 / M / M), -L * L / 2 + 1.5 * L - 2 + ?PI * ?PI / 6 - 2 * (L - 1) * math:log(M) end, (F(M1) + F(M2)) / 2.

eikonal_line({E1, E2}, {M1, M2}, P, E) ->
    L = math:log(4 * E * E), I = lists:sum([begin V = 1 - U, W * eikonal(U * E1 + V * E2, U * U * M1 * M1 + V * V * M2 * M2 + 2 * U * V * P, L) end || {U, W} <- nodes_u()]),
    -(M1 * M1 * eikonal(E1, M1 * M1, L) + M2 * M2 * eikonal(E2, M2 * M2, L) - 2 * P * I) / 2.

%% the correction for t and b from a W* of mass^2 s, in units of as CF / pi. The option final => massless (default) is the inclusive one for
%% a light b quark in closed form, exact the one for its mass, with a cut, whose hard part is a Monte Carlo integral
final(#{mt := Mt, rs := Rs, final := exact, mb := Mb, cut := E, alpha_s := As} = I, B) ->
    {H, D} = hard(top, I), K = B * As * 4 / 3 / ?PI, {delta_final({Mt, Mb, maps:get(gt, I)}, Rs * Rs, E) + H / K, D / K};
final(#{mt := Mt, rs := Rs}, _) -> {delta_final(Mt * Mt / Rs / Rs), 0.0}.

%% inclusive, X = mt^2 / s
-spec delta_final(float()) -> float().
delta_final(X) ->
    Lt = -math:log(X), L1 = math:log(1 - X), D = 1 - X,
    0.75 - (Lt + 1) * L1 + 2 * li2(X)
        + X / (2 * D * D * (2 + X)) * ((5 * D * (1 + X) + 4 * X) * Lt - 3 * D * D * (L1 + 1) - 4 * X * D).

%% virtual and soft: the decay's formulas with - pb for pb, that is pt.pb = - (s - mt^2 - mb^2) / 2. M(u) has two zeros then; the path
%% u = t + i t (1 - t) (tv - t) / tv, M'(tv) = 0, has Im M = - 2 s t (1 - t) (t - tv)^2 / tv < 0 as s + i eps demands
-spec delta_final({float(), float()} | {float(), float(), float()}, float(), float()) -> float().
delta_final({Mt, Mb}, S, E) -> delta_final({Mt, Mb, 0.0}, S, E);
delta_final({Mt, Mb, Gt}, S, E) ->
    P = (S - Mt * Mt - Mb * Mb) / 2, Tv = (Mb * Mb + P) / S, Z = fun(M) -> 1.5 * math:log(M * M) - 2 end,
    Zs = case Gt > 0 of true -> math:log(Mt) - 2 - width_log(Mt, Gt); false -> Z(Mt) end + Z(Mb),
    One = fun(B) ->
        [G, Ct, Cb] = lists:foldl(fun({T, W}, Acc) ->
                                          Y = T * (1 - T) * (Tv - T) / Tv, Dy = ((1 - 2 * T) * (Tv - T) - T * (1 - T)) / Tv,
                                          [X + W * V || {X, V} <- lists:zip(Acc, vertex_c({Mt, B, Gt}, -P, {T, Y}, {1.0, Dy}))]
                                  end, [0.0, 0.0, 0.0], nodes_u()),
        {T0, Tt, Tb} = traces(Mt, B, -P, S), {T0, (G + Zs) * T0 + Ct * Tt + Cb * Tb}
    end,
    {A0, A1} = One(Mb), {B0, B1} = One(-Mb), (A1 + B1) / (A0 + B0) / 2 + soft_final({Mt, Mb, Gt}, P, S, E).

%% vertex/4 for lambda = 1, u and du/dt complex; the real part. With a width int r dr / (r^2 M - i r u mt GT) = log(1 + i M / (u mt GT)) / M
vertex_c({Mt, Mb, Gt}, P, {U1, U2} = U, Du) ->
    V = csub({1.0, 0.0}, U), Uu = cmul(U, U), Vv = cmul(V, V), Uv = cmul(U, V),
    M = cadd(cadd(cs(Mt * Mt, Uu), cs(Mb * Mb, Vv)), cs(2 * P, Uv)), {Mr, Mi} = M, Lm = {math:log(Mr * Mr + Mi * Mi) / 2, math:atan2(Mi, Mr)},
    N = Mr * Mr + Mi * Mi, K = cmul(Du, {Mr / N, -Mi / N}), Re = fun(X) -> element(1, cmul(K, X)) end,
    Ir = case Gt > 0 of false -> cs(0.5, Lm); true -> {Ar, Ai} = cs(1 / (Mt * Gt * (U1 * U1 + U2 * U2)), cmul(M, {U1, -U2})), {math:log((1 - Ai) * (1 - Ai) + Ar * Ar) / 2, math:atan2(Ar, 1 - Ai)} end,
    {K0, K1, K1u, K1v, K2uv, K2uu, K2vv} = {-Re(Ir), -Re({1.0, 0.0}), -Re(U), -Re(V), -Re(Uv) / 2, -Re(Uu) / 2, -Re(Vv) / 2},
    R = {-(2 * P + Mt * Mb), 2 * Mb, 2 * Mt}, S = {-Mt, 2.0, 0.0}, T = {-Mb, 0.0, 2.0}, G = {1.0, 0.0, 0.0}, Pt = {0.0, 1.0, 0.0}, Pb = {0.0, 0.0, 1.0},
    {A, B, C} = comb([{-2 * K0, R}, {4 * Mt * K0, Pb}, {4 * Mb * K0, Pt}, {-2 * Mt * Mb * K0, G},
                      {2 * K1, R}, {2 * Mt * K1u, S}, {2 * Mb * K1v, T}, {-4 * Mt * K1v - 4 * Mb * K1v, Pb}, {-4 * Mt * K1u - 4 * Mb * K1u, Pt},
                      {-2 * K2uv, R}, {-2 * Mt * K2uu, S}, {-2 * Mb * K2vv, T}, {-2 * Mt * Mb * K2uv, G}]),
    [A - element(1, cmul(Du, Lm)) - element(1, Du), B, C].

cadd({A, B}, {C, D}) -> {A + C, B + D}.
csub({A, B}, {C, D}) -> {A - C, B - D}.
cmul({A, B}, {C, D}) -> {A * C - B * D, A * D + B * C}.
cs(K, {A, B}) -> {K * A, K * B}.

%% t and the antiquark b in the rest frame of the W*, lambda = 1
soft_final({_, Mb, Gt}, P, S, E) when Gt > 0 -> -Mb * Mb * eikonal((Mb * Mb + P) / math:sqrt(S), Mb * Mb, math:log(4 * E * E)) / 2;
soft_final({Mt, Mb, _}, P, S, E) ->
    Rs = math:sqrt(S), Et = (Mt * Mt + P) / Rs, Eb = (Mb * Mb + P) / Rs, L = math:log(4 * E * E),
    Itb = lists:sum([begin V = 1 - U, W * eikonal(U * Et + V * Eb, U * U * Mt * Mt + V * V * Mb * Mb + 2 * U * V * P, L) end || {U, W} <- nodes_u()]),
    -(Mt * Mt * eikonal(Et, Mt * Mt, L) + Mb * Mb * eikonal(Eb, Mb * Mb, L) - 2 * P * Itb) / 2.

li2(X) when X > 0.5 -> ?PI * ?PI / 6 - math:log(X) * math:log(1 - X) - li2(1 - X);
li2(X) -> lists:sum([math:pow(X, K) / (K * K) || K <- lists:seq(1, 60)]).

%% int d^3k/w 1/(p.k)^2 / (2 pi) below the energy E, for p of energy En and mass^2 M2, L = log(4 E^2 / lambda^2)
eikonal(En, M2, L) ->
    X = math:sqrt(max(0.0, En * En - M2)) / En,
    (L + case X < 1.0e-6 of true -> -2.0; false -> math:log(M2 / (En * En * (1 + X) * (1 + X))) / X end) / M2.

kallen(S, A, B) -> D = S - A - B, math:sqrt(max(0.0, D * D - 4 * A * B)).

%% 24 Gauss-Legendre points on (A, B)
gauss(A, B) ->
    X = case get({?MODULE, gauss}) of undefined -> Y = legendre(24), put({?MODULE, gauss}, Y), Y; Y -> Y end,
    [{(A + B) / 2 + (B - A) / 2 * T, (B - A) / 2 * W} || {T, W} <- X].
legendre(N) ->
    [begin
         {Z, D} = newton(N, math:cos(?PI * (I - 0.25) / (N + 0.5)), 0), {Z, 2 / ((1 - Z * Z) * D * D)}
     end || I <- lists:seq(1, N)].
newton(N, X, K) ->
    {P1, P0} = lists:foldl(fun(J, {A, B}) -> {((2 * J - 1) * X * A - (J - 1) * B) / J, A} end, {1.0, 0.0}, lists:seq(1, N)),
    D = N * (X * P1 - P0) / (X * X - 1), Y = X - P1 / D, case K < 60 andalso abs(Y - X) > 1.0e-15 of true -> newton(N, Y, K + 1); false -> {Y, D} end.

%% the width with a gluon above the cut, GeV, from the top quark's line (top) or the pair (light), or a cross section in pb at sqrt(s) = rs
-spec hard(top | light, map()) -> estimate().
hard(Line, O) ->
    I = #{alpha := Al, sw2 := Sw2, alpha_s := As, colours := Nc, mt := Mt, mb := Mb, m1 := M1, m2 := M2, mw := Mw, gw := Gw, gt := Gt, cut := E, points := N} = input(O),
    G2 = 4 * ?PI * Al / Sw2, Rs = maps:get(rs, I, 0.0), Small = fun(M) -> max(float(M), 1.0e-6) end, #{copies := Cp, seed := Seed, compound := Cm} = I,
    Par = [float(X) || X <- [Rs, Mt, Mb, Small(M1), Small(M2), Gt, Mw, Gw, G2 * G2 / 4 * 4 / 3 * Nc * 4 * ?PI * As, E]], Kind = {case {Rs == 0, maps:get(process, I, s)} of {true, _} -> 0; {_, s} -> 1; {_, bu} -> 2; {_, bd} -> 3 end, Line =:= top, Cm}, Self = self(),
    Pids = [spawn_link(fun() -> _ = rand:seed(exsss, {Seed, J, 7919}), Self ! {self(), copy(maps:get(backend, O, auto), Kind, Par, [rand:uniform() || _ <- [1, 2, 3, 4, 5]], N, 0.0) / N} end)
            || J <- lists:seq(1, Cp)],
    stat([receive {Pid, X} -> X end || Pid <- Pids]).

stat(L) -> N = length(L), M = lists:sum(L) / N, {M, math:sqrt(lists:sum([(X - M) * (X - M) || X <- L]) / N / max(1, N - 1))}.

copy(erlang, Kind, Par, U, N, S) -> loop(N, U, step(5), Kind, Par, S);
copy(Backend, Kind, Par, U, N, S) ->
    try native(Kind, Par, U, N, S)
    catch error:nif_not_loaded when Backend =:= auto -> copy(erlang, Kind, Par, U, N, S)
    end.
native(_, _, _, 0, S) -> S;
native(Kind, Par, U, N, S) -> K = min(N, 1000000), {ok, {X, U1}} = pq_nif:top_gluon_sum(Kind, Par, U, K), native(Kind, Par, U1, N - K, S + X).

%% the lattice of additive recurrence in K dimensions
step(K) -> [math:pow(1.1347241384015194, -J) || J <- lists:seq(1, K)].

%%% The loop in Erlang: the same points and formulas as topline.rs

loop(0, _, _, _, _, S) -> S;
loop(J, U, A, {Process, Heavy, Cm} = Kind, Par, S) ->
    X = lists:zipwith(fun(P, Q) -> Y = P + Q, if Y >= 1 -> Y - 1; true -> Y end end, U, A),
    loop(J - 1, X, A, Kind, Par, S + case Process of 0 -> decay(Heavy, Cm, Par, X, fun(_, _, [T, B, D, Q], K) -> squared(Heavy, lists:nth(2, Par) * lists:nth(6, Par), T, B, D, Q, K) end); 1 -> production(Heavy, Par, X); _ -> exchange(Process, Heavy, Par, X) end).

%% t -> b S, S -> gluon + pair Q, Q -> f f'; Matrix(S, Q^2, Legs, K) without the resonance. The W is S or Q. log(S - Q) even, and the angle to the radiating quarks in the logarithm
decay(Heavy, Cm, [_, Mt, Mb, Mu, Md, _, Mw, Gw, C, Cut], [U1, U2, U3, U4, U5], Matrix) ->
    T2 = Mt * Mt, B2 = Mb * Mb, Lo = (Mu + Md) * (Mu + Md), Hi = (Mt - Mb) * (Mt - Mb), W2 = Mw * Mw, Mg = Mw * Gw,
    A = math:atan((Lo - W2) / Mg), B = math:atan((Hi - W2) / Mg), Sw = W2 + Mg * math:tan(A + (B - A) * U1),
    D0 = case {Cm, Heavy} of
             {false, _} -> 2 * Cut * Sw / Mt;
             {true, true} -> 2 * Cut * (Cut + math:sqrt(max(0.0, Cut * Cut + Sw)));
             {true, false} -> 2 * Cut * math:sqrt(max(0.0, Sw))
         end,
    Dm = case Heavy of true -> Hi - Sw; false -> Sw - Lo end,
    case Sw =< Lo orelse D0 >= Dm of
        true -> 0.0;
        false ->
            L = math:log(Dm / D0), D = D0 * math:exp(U2 * L), {S, S1} = case Heavy of true -> {Sw + D, Sw}; false -> {Sw, Sw - D} end,
            case S1 =< Lo orelse S >= Hi of
                true -> 0.0;
                false ->
                    Rs = math:sqrt(S), Kt = kallen(T2, B2, S), Pb = Kt / (2 * Mt), Q0 = (T2 + S - B2) / (2 * Mt), E = D / (2 * Rs),
                    {Cg, Wg} = case Heavy of true -> one_side(Kt / (T2 - B2 - S), U3); false -> {1 - 2 * U3, 2.0} end,
                    {K0, K1, _, K3} = K = boost({Q0, 0.0, 0.0, Pb}, Rs, {E, E * math:sqrt(max(0.0, 1 - Cg * Cg)), 0.0, -E * Cg}),
                    case not Cm andalso K0 < Cut of
                        true -> 0.0;
                        false ->
                            Kp = kallen(S1, Mu * Mu, Md * Md),
                            {Cu, Wu} = case Heavy of true -> {1 - 2 * U4, 2.0}; false -> two_sides(Kp / (S1 - abs(Mu * Mu - Md * Md)), U4) end,
                            {Pu, Pd} = split({Q0 - K0, -K1, 0.0, Pb - K3}, S1, K, {Mu, Md}, Cu, 2 * ?PI * U5),
                            Kt / (8 * ?PI * T2) * (D / (8 * ?PI * S) * Wg / 2) * (Kp / (8 * ?PI * S1) * Wu / 2) / (4 * ?PI * ?PI) * (B - A) / Mg * D * L * C / (4 * Mt)
                                * Matrix(S, S1, [{in, {Mt, 0.0, 0.0, 1.0e-30}, Mt}, {out, {Mt - Q0, 0.0, 0.0, -Pb}, Mb}, {antiout, Pd, Md}, {out, Pu, Mu}], K)
                    end
            end
    end.

production(Heavy, [Rs, Mt, Mb, Mu, Md, Gt, Mw, Gw, C, Cut], [_, U2, U3, U4, U5]) ->
    S = Rs * Rs, Lo = (Mt + Mb) * (Mt + Mb), D0 = 2 * Cut * Rs,
    case S - Lo =< D0 of
        true -> 0.0;
        false ->
            L = math:log((S - Lo) / D0), D = D0 * math:exp(U2 * L), S1 = S - D, E = D / (2 * Rs), Ki = kallen(S, Mu * Mu, Md * Md), Pi = Ki / (2 * Rs),
            Eu = (S + Mu * Mu - Md * Md) / (2 * Rs), Ed = (S + Md * Md - Mu * Mu) / (2 * Rs), Kf = kallen(S1, Mb * Mb, Mt * Mt),
            {Cg, Wg} = case Heavy of true -> {1 - 2 * U3, 2.0}; false -> two_sides(Pi / max(Eu, Ed), U3) end,
            {_, K1, _, K3} = K = {E, E * math:sqrt(max(0.0, 1 - Cg * Cg)), 0.0, E * Cg},
            {Cb, Wb} = case Heavy of true -> one_side(Kf / (S1 + Mb * Mb - Mt * Mt), U4); false -> {1 - 2 * U4, 2.0} end,
            {Pb, Pt} = split({Rs - E, -K1, 0.0, -K3}, S1, K, {Mb, Mt}, Cb, 2 * ?PI * U5),
            X = case Heavy of true -> S; false -> S1 end - Mw * Mw, Y = Mw * Gw,
            ?GEV2_PB * (D / (8 * ?PI * S) * Wg / 2) * (Kf / (8 * ?PI * S1) * Wb / 2) / (2 * ?PI) * D * L / (X * X + Y * Y) * C / (2 * Ki) / 4
                * squared(Heavy, Mt * Gt, {antiout, Pb, Mb}, {out, Pt, Mt}, {in, {Eu, 0.0, 0.0, Pi}, Mu}, {antiin, {Ed, 0.0, 0.0, -Pi}, Md}, K)
    end.

%% b along +z, the light quark along -z. The line In -> Out radiates, the other goes Si -> So. Two sets of variables, for the gluon along
%% In and along Out, with the weights Out.k and In.k over their sum
exchange(Process, Heavy, [Rs, Mt, Mb, Mu, Md, Gt, Mw, _, C, Cut], [_, U2, U3, U4, U5]) ->
    {Ma, Mc} = case Process of 2 -> {Mu, Md}; 3 -> {Md, Mu} end, S = Rs * Rs, Ki = kallen(S, Mb * Mb, Ma * Ma), Pi = Ki / (2 * Rs), Ph = 2 * ?PI * U5,
    B = {(S + Mb * Mb - Ma * Ma) / (2 * Rs), 0.0, 0.0, Pi}, A = {(S + Ma * Ma - Mb * Mb) / (2 * Rs), 0.0, 0.0, -Pi},
    {{Ein, _, _, Zi} = In, {Es0, _, _, Zs} = Si, Mo, Msi, Mso} = case Heavy of true -> {B, A, Mt, Ma, Mc}; false -> {A, B, Mc, Mb, Mt} end,
    Matrix = fun(Out, So, K) ->
                     {T, Q} = case Heavy of true -> {Out, So}; false -> {So, Out} end,
                     {L0, L1} = case Process of 2 -> {{in, A, Ma}, {out, Q, Mc}}; 3 -> {{antiout, Q, Mc}, {antiin, A, Ma}} end,
                     squared(Heavy, Mt * Gt, {in, B, Mb}, {out, T, Mt}, L0, L1, K)
             end,
    First = case (S - (Mt + Mc) * (Mt + Mc)) / (2 * Rs) of
                Top when Top > Cut ->
                    L = math:log(Top / Cut), E = Cut * math:exp(U2 * L), {Cg, Wg} = one_side(Pi / Ein, U3),
                    {_, K1, _, K3} = K = {E, E * math:sqrt(max(0.0, 1 - Cg * Cg)), 0.0, E * Cg * sign(Zi)}, S1 = S - 2 * Rs * E, W = math:sqrt(S1),
                    {V0, V1, V2, V3} = boost({Rs - E, K1, 0.0, K3}, W, Si), Kf = kallen(S1, Mso * Mso, Mo * Mo),
                    {X, Y} = exchanged(Mw, {V0, math:sqrt(V1 * V1 + V2 * V2 + V3 * V3), Msi}, {(S1 + Mso * Mso - Mo * Mo) / (2 * W), Kf / (2 * W), Mso}),
                    {Cs, Ws} = pole(X, Y, U4), {So, Out} = split({Rs - E, -K1, 0.0, -K3}, S1, Si, {Mso, Mo}, Cs, Ph), Di = dot(In, K), Do = dot(Out, K),
                    E * E * L * Wg / (8 * ?PI * ?PI) * Kf / (8 * ?PI * S1) * Ws / 2 * Do / (Di + Do) * Matrix(Out, So, K);
                _ -> 0.0
            end,
    M2 = Mo * Mo, Lo = 2 * Cut * M2 / Rs, Hi = (Rs - Mso) * (Rs - Mso) - M2,
    ?GEV2_PB * C / (2 * Ki) / 4 * (First + case Hi > Lo of true -> along_out(Lo, Hi, {S, Rs, Pi, Mw, Cut, Ph}, {In, Si, Es0, Zs, Mo, Msi, Mso}, {U2, U3, U4}, Matrix); false -> 0.0 end).

along_out(Lo, Hi, {S, Rs, Pi, Mw, Cut, Ph}, {In, _, Es0, Zs, Mo, Msi, Mso}, {U2, U3, U4}, Matrix) ->
    L = math:log(Hi / Lo), D = Lo * math:exp(U2 * L), Sx = Mo * Mo + D, W = math:sqrt(Sx), Kf = kallen(S, Mso * Mso, Sx), Px = Kf / (2 * Rs),
    Eo = (S + Mso * Mso - Sx) / (2 * Rs), Ex = (S + Sx - Mso * Mso) / (2 * Rs), Es = D / (2 * W), E0 = max(Cut, Es * W / (Ex + Px)), E1 = Es * (Ex + Px) / W,
    case E1 > E0 andalso Px > 0 of
        false -> 0.0;
        true ->
            Le = math:log(E1 / E0), E = E0 * math:exp(U3 * Le), Cx = max(-1.0, min(1.0, (E * W / Es - Ex) / Px)),
            {X, Y} = exchanged(Mw, {Es0, Pi, Msi}, {Eo, Px, Mso}), {Cs, Ws} = pole(X, Y, U4),
            {_, S1, _, S3} = So = {Eo, Px * math:sqrt(max(0.0, 1 - Cs * Cs)), 0.0, Px * Cs * sign(Zs)}, {K, Out} = split({Ex, -S1, 0.0, -S3}, Sx, So, {0.0, Mo}, -Cx, Ph),
            Di = dot(In, K), Do = D / 2,
            D * L / (2 * ?PI) * Kf / (8 * ?PI * S) * Ws / 2 * D / (8 * ?PI * Sx) * (W * E * Le / (Es * Px)) / 2 * Di / (Di + Do) * Matrix(Out, So, K)
    end.
sign(X) when X < 0 -> -1; sign(_) -> 1.

%% M^2 - (p - p')^2 = A - B cos, and cos evenly in 1 / (A - B cos): {cos, dcos / du / (A - B cos)^2}
exchanged(Mw, {E, P, M}, {E1, P1, M1}) -> {Mw * Mw - M * M - M1 * M1 + 2 * E * E1, 2 * P * P1}.
pole(A, B, U) -> Lo = 1 / (A + B), Hi = 1 / (A - B), Y = Lo + (Hi - Lo) * U, {(A - 1 / Y) / B, (Hi - Lo) / B}.

%% cos evenly in log(1 / b - cos), or in artanh(b cos): {cos, dcos / du}
one_side(B, U) -> Lo = (1 - B) / B, L = math:log((1 + B) / B / Lo), Y = Lo * math:exp(U * L), {1 - (Y - Lo), Y * L}.
two_sides(B, U) -> T = math:atanh(B), Z = math:tanh(T * (2 * U - 1)), {Z / B, (1 - Z * Z) / B * 2 * T}.

%% the pair Q of mass^2 S1, its first member at the angle C, Ph to the gluon in its rest frame
split({Q0, Q1, Q2, Q3} = Q, S1, K, {Ma, Mb}, C, Ph) ->
    W = math:sqrt(S1), {_, X, Y, Z} = boost({Q0, -Q1, -Q2, -Q3}, W, K), N = math:sqrt(X * X + Y * Y + Z * Z), {Za, Zb, Zc} = {X / N, Y / N, Z / N}, T = math:sqrt(Za * Za + Zb * Zb),
    {{Xa, Xb, Xc}, {Ya, Yb, Yc}} = case T > 1.0e-12 of true -> {{Za * Zc / T, Zb * Zc / T, -T}, {-Zb / T, Za / T, 0.0}}; false -> {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}} end,
    P = kallen(S1, Ma * Ma, Mb * Mb) / (2 * W), Si = math:sqrt(max(0.0, 1 - C * C)), A = Si * math:cos(Ph), B = Si * math:sin(Ph),
    {V1, V2, V3} = {P * (A * Xa + B * Ya + C * Za), P * (A * Xb + B * Yb + C * Zb), P * (A * Xc + B * Yc + C * Zc)},
    {boost(Q, W, {math:sqrt(P * P + Ma * Ma), V1, V2, V3}), boost(Q, W, {math:sqrt(P * P + Mb * Mb), -V1, -V2, -V3})}.

boost({Q0, Qx, Qy, Qz}, M, {T, X, Y, Z}) ->
    Qp = Qx * X + Qy * Y + Qz * Z, T1 = (Q0 * T + Qp) / M, F = (T + T1) / (Q0 + M), {T1, X + F * Qx, Y + F * Qy, Z + F * Qz}.

%% sum over spins of |J1.J2|^2; the first two fermions are the top quark's line, Mg = mt GT of the top quark's propagator
squared(Heavy, Mg, A, B, C, D, K) ->
    {{X1, X2}, {Y1, Y2}} = case Heavy of true -> {{A, B}, {C, D}}; false -> {{C, D}, {A, B}} end, Top = fun({_, _, M}) -> case Heavy andalso M =:= max(element(3, A), element(3, B)) of true -> Mg; false -> 0.0 end end,
    Es = case Heavy andalso Mg > 0 of
             true -> [{-1, {1.0, 0.0, 0.0, 0.0}}, {1, {0.0, 1.0, 0.0, 0.0}}, {1, {0.0, 0.0, 1.0, 0.0}}, {1, {0.0, 0.0, 0.0, 1.0}}];
             false -> [{1, X} || X <- pols(K)]
         end,
    Plain = plain(Y1, Y2),
    lists:sum([begin {R, I} = mink8(J, Y), Sg * (R * R + I * I) end || {Sg, E} <- Es, J <- radiating(X1, X2, K, E, {Top(X1), Top(X2)}, {1, 1}), Y <- Plain]).

%% a line's left-handed currents for the four helicities, in the order of radiating/6
plain(A, B) -> [element(1, pq_ee_four:current(sp(B, H2), sp(A, H1))) || H2 <- [-1, 1], H1 <- [-1, 1]].
sp({Leg, P, M}, H) -> pq_ee_four:spinor(Leg, P, M, H).

%% the left-handed currents with a gluon, or a photon that couples to the two fermions with the charges Ca and Cb; next to a top quark with a width the factor z / (z - i g), z = 2 p.k with the propagator's sign
radiating({La, Pa, Ma} = A, {Lb, Pb, Mb} = B, K, E, {Ga, Gb}, {Ca, Cb}) ->
    S1 = case La of in -> -1; _ -> 1 end, S2 = case Lb of out -> 1; _ -> -1 end, Da = 2 * S1 * dot(Pa, K), Db = 2 * S2 * dot(Pb, K),
    Qa = lin(-S1, Pa, -1, K), Qb = lin(S2, Pb, 1, K), F = fun(C, D, G) -> N = D * D + G * G, {C * D * D / N, -C * D * G / N} end, Fa = F(Ca, Da, Ga), Fb = F(Cb, Db, Gb),
    [begin
         Ua = sp(A, H1), Ub = sp(B, H2),
         {Ja, _} = pq_ee_four:current(Ub, prop(Qa, Ma, Da, pq_ee_line:slash(E, 1.0, 1.0, Ua))), {Jb, _} = pq_ee_four:current(prop(Qb, Mb, Db, pq_ee_line:slash(E, 1.0, 1.0, Ub)), Ua),
         list_to_tuple(lists:zipwith(fun(X, Y) -> X + Y end, turn(Fa, tuple_to_list(Ja)), turn(Fb, tuple_to_list(Jb))))
     end || H2 <- [-1, 1], H1 <- [-1, 1]].
turn(_, []) -> [];
turn({F, G} = Z, [R, I | T]) -> [F * R - G * I, F * I + G * R | turn(Z, T)].
prop(Q, M, D, Psi) -> list_to_tuple([(Y + M * X) / D || {X, Y} <- lists:zip(tuple_to_list(Psi), tuple_to_list(pq_ee_line:slash(Q, 1.0, 1.0, Psi)))]).
lin(A, {A0, A1, A2, A3}, B, {B0, B1, B2, B3}) -> {A * A0 + B * B0, A * A1 + B * B1, A * A2 + B * B2, A * A3 + B * B3}.
dot({A, B, C, D}, {A1, B1, C1, D1}) -> A * A1 - B * B1 - C * C1 - D * D1.
mink8({A0, A1, A2, A3, A4, A5, A6, A7}, {C0, C1, C2, C3, C4, C5, C6, C7}) ->
    {A0 * C0 - A1 * C1 - A2 * C2 + A3 * C3 - A4 * C4 + A5 * C5 - A6 * C6 + A7 * C7, A0 * C1 + A1 * C0 - A2 * C3 - A3 * C2 - A4 * C5 - A5 * C4 - A6 * C7 - A7 * C6}.
pols({E, X, Y, Z}) ->
    T = math:sqrt(X * X + Y * Y),
    case T > 1.0e-12 * E of true -> [{0.0, X * Z / (E * T), Y * Z / (E * T), -T / E}, {0.0, -Y / T, X / T, 0.0}]; false -> [{0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}] end.
