%% q qbar -> gamma g g at tree level with massive quarks: a prompt photon with a hard gluon more, for quarks of given helicities.
%%
%% The amplitude is e Q g^2 (T2 T1 A12 + T1 T2 A21). Each colour order has the photon in the three places along the quark line, with
%% the gluons attached in the order of its indices from the quark on, and the photon on either side of the pair's current
%%   J12 = (2 (k2.e1) e2 - 2 (k1.e2) e1 + (e1.e2) (k1 - k2)) / (k1 + k2)^2,   J21 = - J12,
%% which makes each order gauge invariant. The colour sums are tr T1 T2 T2 T1 = 16/3 and tr T1 T2 T1 T2 = -2/3, the average 1/9, and
%% two equal gluons give 1/2. Phase space with x = 2 Egamma / sqrt(s), Mgg^2 = s (1 - x):
%%   d sigma = 1/(2 s beta) s dx/(2 pi) x/(16 pi) dcos(gamma) dcos* /(16 pi) dphi*/(2 pi) |A|^2,
%% sampled evenly in log(x / (1 - x)), in the photon's rapidity, in artanh(x' cos*), x' = x / (2 - x), and in phi*. The points are the
%% lattice of pq_ee_hard; the loop is in Rust (native/pq_nif/src/prompt.rs) when the library is there.
-module(pq_qq_prompt).
-export([helicity_totals/2, total/3, orders/6]).

-type estimate() :: {float(), float()}.
-define(PI, 3.141592653589793).
-define(GEV2_PB, 3.8937937e8).

%% pb with its error. The polarisations are those of the quark and of the antiquark, 1 for right-handed
-spec total(number(), {number(), number()}, map()) -> estimate().
total(Rs, {P1, P2}, Opts) ->
    stat([(1 - P1) * (1 - P2) / 4 * A + (1 - P1) * (1 + P2) / 4 * B + (1 + P1) * (1 - P2) / 4 * C + (1 + P1) * (1 + P2) / 4 * D
          || [A, B, C, D] <- copies(float(Rs), Opts)]).

%% Options: alpha, alpha_s (0.1178), charge (2/3), mass (1.67), and the cuts of https://arxiv.org/abs/2506.09700: omega (every energy above
%% this part of the beam's, 1.0e-4), cos_max (cos 20 degrees), mgg (1.0 GeV); points (100000 per copy), copies (8), seed (1),
%% backend (auto, rust, erlang)
-spec helicity_totals(number(), map()) -> #{'--' | '-+' | '+-' | '++' => estimate()}.
helicity_totals(Rs, Opts) ->
    L = copies(float(Rs), Opts), maps:from_list([{K, stat([lists:nth(I, X) || X <- L])} || {I, K} <- [{1, '--'}, {2, '-+'}, {3, '+-'}, {4, '++'}]]).

copies(Rs, Opts) ->
    G = fun(K, D) -> float(maps:get(K, Opts, D)) end, Seed = maps:get(seed, Opts, 1), N = maps:get(points, Opts, 100000), Self = self(),
    Par = [Rs, G(alpha, 1 / 137.035999084), G(alpha_s, 0.1178), G(charge, 2 / 3), G(mass, 1.67), G(omega, 1.0e-4), G(cos_max, math:cos(?PI / 9)), G(mgg, 1.0)],
    Pids = [spawn_link(fun() -> _ = rand:seed(exsss, {Seed, J, 7919}), U = [rand:uniform() || _ <- [1, 2, 3, 4, 5]],
                                Self ! {self(), copy(maps:get(backend, Opts, auto), Par, U, N)} end) || J <- lists:seq(1, maps:get(copies, Opts, 8))],
    [receive {Pid, X} -> X end || Pid <- Pids].

stat(L) -> N = length(L), M = lists:sum(L) / N, {M, math:sqrt(lists:sum([(X - M) * (X - M) || X <- L]) / N / max(1, N - 1))}.

copy(erlang, Par, U, N) -> A = [math:pow(1.1347241384015194, -J) || J <- [1, 2, 3, 4, 5]], [X / N || X <- loop(N, U, A, Par, [0.0, 0.0, 0.0, 0.0])];
copy(Backend, Par, U, N) ->
    try native(Par, U, N, [0.0, 0.0, 0.0, 0.0]) of S -> [X / N || X <- S]
    catch error:nif_not_loaded when Backend =:= auto -> copy(erlang, Par, U, N)
    end.
native(_, _, 0, S) -> S;
native(Par, U, N, S) -> K = min(N, 1000000), {ok, {S1, U1}} = pq_nif:qq_prompt_sum(Par, U, K), native(Par, U1, N - K, add(S, S1)).
add(A, B) -> lists:zipwith(fun(X, Y) -> X + Y end, A, B).

loop(0, _, _, _, S) -> S;
loop(J, U, A, Par, S) ->
    X = lists:zipwith(fun(P, Q) -> Y = P + Q, if Y >= 1 -> Y - 1; true -> Y end end, U, A),
    loop(J - 1, X, A, Par, case point(Par, X) of none -> S; W -> add(S, W) end).

point([Rs, Al, As, Qf, M, W0, Cm, Mgg], [U1, U2, U3, U4, _]) ->
    S = Rs * Rs, E = Rs / 2,
    La = math:log(W0 / (1 - W0)), Lx = math:log(S / (Mgg * Mgg) - 1) - La, R = math:exp(La + U1 * Lx), X = R / (1 + R),
    Eta = math:atanh(Cm), C = math:tanh(Eta * (2 * U2 - 1)), Si = math:sqrt(1 - C * C), Eg = E * X, Kg = {Eg, Eg * Si, 0.0, Eg * C},
    B = X / (2 - X), T = math:atanh(B), Z = math:tanh(T * (2 * U3 - 1)), Cs = Z / B, Ss = math:sqrt(max(0.0, 1 - Cs * Cs)), Ph = 2 * ?PI * U4,
    % the pair's frame, its axis against the photon; the first gluon
    Eh = E * (1 - X / 2), E1 = Eh * (1 + Z), L1 = Eh * (B + Cs), Pt = E * math:sqrt(1 - X) * Ss, Tx = Pt * math:cos(Ph), Ty = Pt * math:sin(Ph),
    K1 = {E1, -L1 * Si + Tx * C, Ty, -L1 * C - Tx * Si}, {_, X1, Y1, Z1} = K1, K2 = {Rs - Eg - E1, -Eg * Si - X1, -Y1, -Eg * C - Z1},
    In = fun({En, _, _, Kz}) -> En > W0 * E andalso abs(Kz) < Cm * En end,
    case In(K1) andalso In(K2) of
        false -> none;
        true ->
            Beta = math:sqrt(1 - M * M / (E * E)),
            W = ?GEV2_PB / (2 * S * Beta) / 2 * S / (2 * ?PI) * X / (16 * ?PI) / (16 * ?PI) * X * (1 - X) * Lx * (1 - C * C) * 2 * Eta * (1 - Z * Z) / B * 2 * T
                * 4 * ?PI * Al * Qf * Qf * 16 * ?PI * ?PI * As * As / 9,
            [W * V || V <- squared({E, M}, Kg, K1, K2)]
    end.

%% the four quark helicities {--, -+, +-, ++}: 16/3 (|A12|^2 + |A21|^2) - 4/3 Re A12 A21*, over the polarisations
squared(El, Kg, K1, K2) ->
    Es = [{G, A, B} || G <- pols(Kg), A <- pols(K1), B <- pols(K2)],
    [lists:sum([begin
                    {{X, Y}, {V, W}} = orders(El, {Hq, Ha}, {Kg, G}, {K1, A}, {K2, B}, 1.0),
                    16 / 3 * (X * X + Y * Y + V * V + W * W) - 4 / 3 * (X * V + Y * W)
                end || {G, A, B} <- Es]) || Hq <- [-1, 1], Ha <- [-1, 1]].

%% two real vectors across a light-like momentum
pols({E, X, Y, Z}) ->
    T = math:sqrt(X * X + Y * Y),
    case T > 1.0e-12 * E of true -> [{0.0, X * Z / (E * T), Y * Z / (E * T), -T / E}, {0.0, -Y / T, X / T, 0.0}]; false -> [{0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}] end.

%% {A12, A21} for the beams' {energy, mass}, helicities of quark and antiquark, and {momentum, polarisation} of the photon and the gluons;
%% C multiplies the three-gluon vertex (1 in QCD)
-spec orders({float(), float()}, {1 | -1, 1 | -1}, {pq_ee_line:vec(), pq_ee_line:vec()}, {pq_ee_line:vec(), pq_ee_line:vec()},
             {pq_ee_line:vec(), pq_ee_line:vec()}, float()) -> {{float(), float()}, {float(), float()}}.
orders({E, M} = El, {Hq, Ha}, {Kg, Eg}, {K1, E1}, {K2, E2}, C) ->
    P = math:sqrt(E * E - M * M), U = pq_ee_line:u(El, Hq), V = pq_ee_line:v(El, Ha), Sl = fun(A, X) -> pq_ee_line:slash(A, 1.0, 1.0, X) end,
    Qu = fun({K, A}) -> prop(comb(1.0, {E, 0.0, 0.0, P}, -1.0, K), M, -2 * mink({E, 0.0, 0.0, P}, K), Sl(A, U)) end,
    Qv = fun({K, A}) -> prop(comb(1.0, K, -1.0, {E, 0.0, 0.0, -P}), M, -2 * mink({E, 0.0, 0.0, -P}, K), Sl(A, V)) end,
    [Ug, U1, U2] = [Qu(B) || B <- [{Kg, Eg}, {K1, E1}, {K2, E2}]], [Vg, V1, V2] = [Qv(B) || B <- [{Kg, Eg}, {K1, E1}, {K2, E2}]],
    D = C / (2 * mink(K1, K2)), J = comb(2 * D * mink(K2, E1), E2, -2 * D * mink(K1, E2), E1), Jc = comb(1.0, J, D * mink(E1, E2), comb(1.0, K1, -1.0, K2)),
    {G, H} = cadd(pq_ee_line:dot(V, Sl(Jc, Ug)), pq_ee_line:dot(Vg, Sl(Jc, U))),
    % the first gluon at the quark: photon in the middle, at the quark, at the antiquark
    Line = fun(Ua, Ea, Eb, Vb) -> cadd(cadd(pq_ee_line:dot(Vb, Sl(Eg, Ua)), pq_ee_line:dot(Vb, Sl(Ea, Ug))), pq_ee_line:dot(Vg, Sl(Eb, Ua))) end,
    {cadd(Line(U1, E1, E2, V2), {G, H}), cadd(Line(U2, E2, E1, V1), {-G, -H})}.

prop(Q, M, D, Psi) ->
    list_to_tuple([(B + M * A) / D || {A, B} <- lists:zip(tuple_to_list(Psi), tuple_to_list(pq_ee_line:slash(Q, 1.0, 1.0, Psi)))]).
comb(A, {A0, A1, A2, A3}, B, {B0, B1, B2, B3}) -> {A * A0 + B * B0, A * A1 + B * B1, A * A2 + B * B2, A * A3 + B * B3}.
mink({A, B, C, D}, {A1, B1, C1, D1}) -> A * A1 - B * B1 - C * C1 - D * D1.
cadd({A, B}, {C, D}) -> {A + C, B + D}.
