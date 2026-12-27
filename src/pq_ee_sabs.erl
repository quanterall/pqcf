%% Small-angle Bhabha scattering e- e+ -> e- e+ (gamma) in first order, photon exchange in t with radiation from each lepton line
%% separately (no interference of the two lines, no s channel), for event selections of luminosity monitors.
%%
%% With L = log(-t/m^2), Delta = omega/E, each line has the correction for its vertex and soft photons (energy below omega in the
%% centre of mass)
%%   (alpha/pi) (2 (L - 1) log Delta + 3/2 L - 2 - pi^2/6 - log^2(s/-t)/2 - Li2(1 - s/-t)),
%% whose last three terms vanish at small angles. Hard photon from the line p1 -> p3, p4 = p2 - q the other lepton, t = q^2:
%%   d sigma = 1/(2 s) dk3 dt/(16 pi^2 s) dk1 dphi/(16 pi^2 D) |M|^2,   k1 = 2 p1.k, k3 = 2 p3.k = s - 2 sqrt(s) E4, W^2 = m^2 + k3,
%%   |M|^2 = -4 e^6 ((s^2 + u^2 + s1^2 + u1^2)/(t k1 k3) + 2 m^2/t^2 ((s1^2 + u^2)/k1^2 + (s^2 + u1^2)/k3^2)),
%% s, u = -2 p2.p3, s1 = 2 p3.p4, u1 = -2 p1.p4; D = ((W^2 + m^2 - t)^2 - 4 m^2 W^2)^(1/2) and
%% 2 m^2/(A + D) < k1/k3 < (A + D)/(2 W^2), A = W^2 + m^2 - t. log k3, log(k1/k3), log(1 - cos theta4) and phi are sampled evenly.
%% The mass is kept where it is divided by k1 or k3. For p4 at any angle, -t = tmin + 2 E E4 (1 - cos theta4) with tmin = m^2 x^2 / (1 - x),
%% x = 1 - E4 / E, and |M|^2 has the factor 1 - 2 m^2 x^2 / (-t (1 + (1 - x)^2)) of the flux of nearly real photons: then p1 scatters on
%% such a photon, and k or p3 can go to the side of p4 (arms_calo only, Z > 0.11). The points are the lattice of pq_ee_hard; the loop is in Rust
%% (native/pq_nif/src/sabs.rs) when the library is there.
%%
%% Selections {Kind, Theta1, Theta2, Z}, angles from the lepton's own beam in rad:
%%   bare        both leptons in the range, (p3 + p4)^2 > Z s                                (BARE1 of hep-ph/9602393)
%%   calo        the same, with the energies in cones of 0.010 rad around them, E E' > Z E^2 (CALO1)
%%   arms_bare   both leptons in the range with energies above Z E
%%   arms_calo   in the range on each side any of the three particles with an energy above Z E, the others at any angle
%%   {arms_calo, Theta0}  the same, with the angles of both leptons above Theta0
-module(pq_ee_sabs).
-export([cross_sections/3, line/3, squared/5]).
-export_type([selection/0]).

-type selection() :: {bare | calo | arms_bare | arms_calo | {arms_calo, float()}, float(), float(), float()}.
-define(PI, 3.141592653589793).
-define(GEV2_PB, 3.8937937e8).

%% pb: the lowest order and, for each selection, the first-order correction with its error. All selections must have the same angles.
%% Options: alpha, me, omega (1.0e-5 of the beam energy), points (100000 per copy), copies (8), seed (1), backend (auto, rust, erlang)
-spec cross_sections(number(), [selection()], map()) -> {float(), [{float(), float()}]}.
cross_sections(Rs0, [{_, T1, T2, _} | _] = Sels, Opts) ->
    Rs = float(Rs0), [] = [X || {_, A, B, _} = X <- Sels, A /= T1 orelse B /= T2],
    Al = maps:get(alpha, Opts, 1 / 137.035999084), Me = maps:get(me, Opts, 0.51099895e-3), W = maps:get(omega, Opts, 1.0e-5) * Rs / 2,
    N = maps:get(points, Opts, 100000), Seed = maps:get(seed, Opts, 1), Self = self(),
    {B, V} = born_virtual(Rs, Al, Me, W, T1, T2),
    Par = [Rs, Al, Me, W, float(T1), float(T2)], Main = {float(T1), float(T2), N},
    % outside its range p4 counts only if another particle replaces it
    Regions = case [K || {K, _, _, _} <- Sels, K =/= bare, K =/= calo, K =/= arms_bare] of [] -> [Main]; _ -> [Main, {0.0, float(T1), N div 4}, {float(T2), 3.0, N div 4}] end,
    Sel = [begin {C, T0} = kind(K), {C, float(Z), T0} end || {K, _, _, Z} <- Sels],
    Pids = [spawn_link(fun() -> _ = rand:seed(exsss, {Seed, J, 7919}), Sh = [rand:uniform() || _ <- [1, 2, 3, 4, 5]],
                                Self ! {self(), lists:foldl(fun({Lo, Hi, Np}, A) -> add(A, copy(maps:get(backend, Opts, auto), Par ++ [Lo, Hi], Sel, Sh, Np)) end, [0.0 || _ <- Sel], Regions)} end) || J <- lists:seq(1, maps:get(copies, Opts, 8))],
    Vs = [receive {Pid, X} -> X end || Pid <- Pids],
    % two lines
    {B, [begin {M, D} = stat([lists:nth(I, X) || X <- Vs]), {V + 2 * M, 2 * D} end || I <- lists:seq(1, length(Sels))]}.

kind({arms_calo, T}) -> {3, float(T)};
kind(K) -> {maps:get(K, #{bare => 0, calo => 1, arms_bare => 2, arms_calo => 3}), 0.0}.
stat(L) -> N = length(L), M = lists:sum(L) / N, {M, math:sqrt(lists:sum([(X - M) * (X - M) || X <- L]) / N / max(1, N - 1))}.

%% the lowest order pi alpha^2 (s^2 + u^2)/(s t^2) dcos, and with the two lines' corrections; Simpson in log(1 - cos)
born_virtual(Rs, Al, Me, W, T1, T2) ->
    S = Rs * Rs, A = math:log(vers(T1)), H = (math:log(vers(T2)) - A) / 400,
    lists:foldl(fun(I, {B, V}) ->
                        X = math:exp(A + I * H), T = -S * X / 2, U = -S - T,
                        F = H / 3 * (if I =:= 0; I =:= 400 -> 1; true -> 2 + 2 * (I rem 2) end) * X * ?GEV2_PB * ?PI * Al * Al * (S * S + U * U) / (S * T * T),
                        {B + F, V + F * 2 * line(T, S, #{alpha => Al, me => Me, omega => W})}
                end, {0.0, 0.0}, lists:seq(0, 400)).
vers(T) -> X = math:sin(T / 2), 2 * X * X.

%% vertex and soft photons of one line, relative to the lowest order
-spec line(float(), float(), map()) -> float().
line(T, S, #{alpha := Al, me := Me, omega := W}) ->
    L = math:log(-T / (Me * Me)), X = S / -T, Lx = math:log(X),
    Al / ?PI * (2 * (L - 1) * math:log(2 * W / math:sqrt(S)) + 1.5 * L - 2 - ?PI * ?PI / 6 - Lx * Lx / 2 - li2(1 - X)).

%% Li2(-z), z >= 0, by inversion and the series in log(1 + z)
li2(X) when X < -1 -> L = math:log(-X), -?PI * ?PI / 6 - L * L / 2 - li2(1 / X);
li2(X) when X =< 0 ->
    A = -math:log(1 - X), A2 = A * A,
    A * (1 - A / 4 + A2 * (1 / 36 - A2 * (1 / 3600 - A2 * (1 / 211680 - A2 * (1 / 10886400 - A2 / 526901760))))).

%% |M|^2 / e^6 averaged over the beams' spins; {S, U, S1, U1}, t, m^2
-spec squared({float(), float(), float(), float()}, float(), float(), float(), float()) -> float().
squared({S, U, S1, U1}, T, K1, K3, M2) ->
    -4 * ((S * S + U * U + S1 * S1 + U1 * U1) / (T * K1 * K3) + 2 * M2 / (T * T) * ((S1 * S1 + U * U) / (K1 * K1) + (S * S + U1 * U1) / (K3 * K3))).

copy(erlang, Par, Sel, Sh, N) ->
    A = [math:pow(1.1347241384015194, -J) || J <- [1, 2, 3, 4, 5]],
    [X / N || X <- loop(N, Sh, A, Par, Sel, [0.0 || _ <- Sel])];
copy(Backend, Par, Sel, Sh, N) ->
    try native(Par, Sel, Sh, N, [0.0 || _ <- Sel]) of S -> [X / N || X <- S]
    catch error:nif_not_loaded when Backend =:= auto -> copy(erlang, Par, Sel, Sh, N)
    end.
add(A, B) -> lists:zipwith(fun(X, Y) -> X + Y end, A, B).
native(_, _, _, 0, S) -> S;
native(Par, Sel, Sh, N, S) ->
    K = min(N, 1000000), {ok, {S1, Sh1}} = pq_nif:ee_sabs_sum(Par, Sel, Sh, K), native(Par, Sel, Sh1, N - K, add(S, S1)).

loop(0, _, _, _, _, S) -> S;
loop(J, U, A, Par, Sel, S) ->
    X = lists:zipwith(fun(P, Q) -> Y = P + Q, if Y >= 1 -> Y - 1; true -> Y end end, U, A),
    loop(J - 1, X, A, Par, Sel, case point(Par, X) of none -> S; {W, Ev} -> lists:zipwith(fun(Q, Se) -> case pass(Se, Par, Ev) of true -> Q + W; false -> Q end end, S, Sel) end).

%% the weight in pb and the momenta p3, k (from p1 = +z) and p4
point([Rs, Al, Me, W0, T1, _, Lo, Hi], [U1, U2, U3, U4, _]) ->
    S = Rs * Rs, E = Rs / 2, M2 = Me * Me,
    A0 = if Lo =:= T1 -> W0 * M2 / E; true -> 0.01 * S end, La = math:log(0.99 * S / A0), K3 = A0 * math:exp(U1 * La), E4 = (S - K3) / (2 * Rs),
    Xg = 1 - E4 / E, Tm = M2 * Xg * Xg / (1 - Xg), Q4 = 2 * E * E4, V1 = math:log(Tm + Q4 * vers(Lo)), Lv = math:log(Tm + Q4 * vers(Hi)) - V1, T = -math:exp(V1 + U2 * Lv),
    V = min(2.0, max(0.0, (-T - Tm) / Q4)), Fl = 1 - 2 * M2 * Xg * Xg / (-T * (1 + (1 - Xg) * (1 - Xg))),
    W2 = M2 + K3, W = math:sqrt(W2), A = W2 + M2 - T, D = math:sqrt(A * A - 4 * M2 * W2),
    Y0 = 2 * M2 / (A + D), Ly = math:log((A + D) / (2 * W2) / Y0), Y = Y0 * math:exp(U3 * Ly), K1 = K3 * Y,
    S4 = math:sqrt(V * (2 - V)), P4 = {E4, E4 * S4, 0.0, -E4 * (1 - V)},
    % the frame of p3 + k = Q; 1 - cos of the photon's angle to p1 from k1
    {Q0, Qx, _, Qz} = Q = {Rs - E4, -E4 * S4, 0.0, E4 * (1 - V)},
    G = E * (Q0 - Qz) / W, F = (E + G) / (Q0 + W), Ax0 = -F * Qx, Az0 = E - F * Qz, An = math:sqrt(Ax0 * Ax0 + Az0 * Az0), Ax = Ax0 / An, Az = Az0 / An,
    Ks = K3 / (2 * W), O = min(2.0, max(0.0, 2 * W2 * (Y - Y0) / D)), Cs = 1 - O, Ss = math:sqrt(O * (2 - O)), Ph = 2 * ?PI * U4, Sc = Ss * math:cos(Ph), Sn = Ss * math:sin(Ph),
    K = {K0, _, _, _} = boost(Q, W, {Ks, Ks * (Cs * Ax - Sn * Az), Ks * Sc, Ks * (Cs * Az + Sn * Ax)}),
    case K0 < W0 of
        true -> none;
        false ->
            P3 = sub(Q, K), S1 = 2 * dot(P3, P4), Us = -2 * E * (element(1, P3) + element(4, P3)), Uq = -2 * E * E4 * (2 - V),
            Ee = 4 * ?PI * Al,
            Wt = ?GEV2_PB / (2 * S) / (16 * ?PI * ?PI * S) / (16 * ?PI * ?PI * D) * Ee * Ee * Ee * squared({S, Us, S1, Uq}, T, K1, K3, M2) * Fl
                * K3 * La * -T * Lv * K1 * Ly * 2 * ?PI,
            {Wt, {P3, K, P4, V}}
    end.

boost({Q0, Q1, Q2, Q3}, M, {V0, V1, V2, V3}) ->
    Qp = Q1 * V1 + Q2 * V2 + Q3 * V3, T = (Q0 * V0 + Qp) / M, F = (V0 + T) / (Q0 + M), {T, V1 + F * Q1, V2 + F * Q2, V3 + F * Q3}.
sub({A, B, C, D}, {A1, B1, C1, D1}) -> {A - A1, B - B1, C - C1, D - D1}.
dot({A, B, C, D}, {A1, B1, C1, D1}) -> A * A1 - B * B1 - C * C1 - D * D1.
theta({_, X, Y, Z}) -> math:atan2(math:sqrt(X * X + Y * Y), Z).

%% p4 is in the range by construction for the kinds 0, 1, 2
pass({Kind, _, _}, [_, _, _, _, T1, _, Lo, _], _) when Kind < 3, Lo =/= T1 -> false;
pass({Kind, Z, T0}, [Rs, _, _, _, T1, T2, _, _], {P3, K, P4, _}) ->
    E = Rs / 2, E3 = element(1, P3), E4 = element(1, P4), Ek = element(1, K), A3 = theta(P3), In = fun(A) -> A > T1 andalso A < T2 end,
    case Kind of
        0 -> In(A3) andalso 2 * dot(P3, P4) > Z * Rs * Rs;
        1 -> In(A3) andalso (E3 + near(P3, K, Ek)) * (E4 + near(P4, K, Ek)) > Z * E * E;
        2 -> In(A3) andalso E3 > Z * E andalso E4 > Z * E;
        3 -> A4 = ?PI - theta(P4), Hits = [A || {A, En} <- [{A3, E3}, {theta(K), Ek}, {?PI - A4, E4}], En > Z * E],
             A3 >= T0 andalso A4 >= T0 andalso lists:any(In, Hits) andalso lists:any(fun(A) -> In(?PI - A) end, Hits)
    end.
%% the photon's energy if it is within 0.010 rad of the lepton
near({P0, _, _, _} = P, {_, _, _, _} = K, Ek) -> case dot(P, K) < P0 * Ek * 4.9999583334722215e-5 of true -> Ek; false -> 0.0 end.
