%% A colourless boson's decay into a quark and an antiquark with one gluon, first order in alpha_s, all masses: W -> q1 q2, Z -> q q, H -> q q.
%%
%%   Gamma = Gamma0 (1 + CF alpha_s / pi delta),   delta = virtual + soft (gluon energy below E in the boson's rest frame) + hard.
%%
%% Currents: v (gamma^mu), a (gamma^mu gamma_5), s (1), p (gamma_5); a and p are v and s with - m1 for m1. The scalar's coupling is proportional to the
%% pole mass, which is renormalised on shell.
%%
%% virtual/5: with K = u pt + (1 - u) pb, pt = - p2, pb = p1 it is the vertex of the top quark's decay (pq_top_gluon) at a mass^2 above the pair's threshold.
%%   M(u) = K^2 - i 0 has two zeros between 0 and 1. In t = log(u / (1 - u)) the path is t + 0.6 i tanh((t - t0) / 3), t0 between the zeros,
%%   which passes both on the side of - i 0; the integrands are smooth there for any small mass. The gluon's mass is 1 in the unit of the
%%   masses, and cancels in virtual + soft.
%% hard/6: traces by pq_dirac as polynomials in 2 p1.k, 2 p2.k and p1.p2, two integrations, in logarithms at the soft and the collinear ends.
-module(pq_qcd_pair).
-export([delta/2, parts/6, born/4, width/2, top/3]).

-define(PI, 3.141592653589793).
-type current() :: v | a | s | p.

%% correction in parts of the lowest order for a list of currents [{Current, Coupling^2}] that do not interfere.
%% Options: mass (of the boson), m1, m2, alpha_s, cut (default 1e-8 mass; the error is linear in it, 70 cut / mass for the lightest quarks), nodes (default 24)
-spec delta([{current(), number()}], map()) -> float().
delta(Currents, #{mass := M, m1 := M1, m2 := M2, alpha_s := As} = O) ->
    M1 + M2 < M orelse error({pq_qcd_pair, {below_threshold, M}}),
    E = maps:get(cut, O, 1.0e-8 * M), N = maps:get(nodes, O, 24),
    L = [{C2 * born(K, M * M, M1, M2), lists:sum(tuple_to_list(parts(K, M * M, M1, M2, E, N)))} || {K, C2} <- Currents, C2 =/= 0],
    As * 4 / 3 / ?PI * lists:sum([B * D || {B, D} <- L]) / lists:sum([B || {B, _} <- L]).

%% {virtual, soft, hard} in units of CF alpha_s / pi; the first two at a gluon mass of 1 in the masses' unit
-spec parts(current(), float(), float(), float(), float(), pos_integer()) -> {float(), float(), float()}.
parts(K, S, M1, M2, E, N) -> {virtual(K, S, M1, M2, N), soft(S, M1, M2, E, N), hard(K, S, M1, M2, E, N)}.

%% the lowest order without couplings and colours: the sum over spins times the phase space
-spec born(current(), float(), float(), float()) -> float().
born(K, S, M1, M2) -> spins(K, S, M1, M2) * kallen(S, M1 * M1, M2 * M2) / (8 * ?PI * S).

%% lowest order in units of the boson's coupling^2: with (v, a) of gamma^mu (v - a gamma_5) and three colours, GeV
-spec width([{current(), number()}], map()) -> float().
width(Currents, #{mass := M, m1 := M1, m2 := M2} = O) -> maps:get(colours, O, 3) / (6 * M) * lists:sum([C2 * born(K, M * M, M1, M2) || {K, C2} <- Currents, lists:member(K, [v, a])]).

flip(a, M) -> {v, -M};
flip(p, M) -> {s, -M};
flip(K, M) -> {K, M}.

spins(K0, S, M0, M2) ->
    {K, M1} = flip(K0, M0), P = (S - M1 * M1 - M2 * M2) / 2,
    case K of
        s -> 4 * (P - M1 * M2);
        v -> 4 * (2 * P + 4 * M1 * M2 + 2 * (P + M1 * M1) * (P + M2 * M2) / S - P - M1 * M2)
    end.

virtual(K0, S, M0, M2, N) ->
    {K, Mb} = flip(K0, M0), Mt = M2, P = -(S - Mb * Mb - Mt * Mt) / 2, T0 = middle(S, Mb, Mt),
    [J, Iu, Iv, Iuu, Iuv, Ivv, Li] =
        sums([begin
                  M = cadd(cadd(sc(Mt * Mt, cmul(U, U)), sc(Mb * Mb, cmul(V, V))), sc(2 * P, cmul(U, V))), L = clog(M), I = cdiv({1.0, 0.0}, M),
                  [element(1, cmul(W, X)) || X <- [cmul(L, I), cmul(U, I), cmul(V, I), cmul(cmul(U, U), I), cmul(cmul(U, V), I), cmul(cmul(V, V), I), L]]
              end || {U, V, W} <- path(N, T0)]),
    Fields = lists:sum([-(4 - 3 * math:log(M * M)) / 2 || M <- [Mt, Mb]]),
    case K of
        s ->
            % 8 (- log D) - 8 - N0 / D with N0 = 4 A.B + 4 mt mb - 2 mb B - 2 mt A between the spinors, and the mass in the coupling
            Vx = -4 * Li - 2 * P * J - 2 * ((Mt * Mb - Mt * Mt - 2 * P) * Iu + (Mt * Mb - Mb * Mb - 2 * P) * Iv) - 2, (Vx + Fields - 4 + 3 * math:log(abs(Mt * Mb))) / 2;
        v ->
            % each as {gamma, pt, pb}, see pq_top_gluon
            R = {-(2 * P + Mt * Mb), 2 * Mb, 2 * Mt}, Sx = {-Mt, 2.0, 0.0}, T = {-Mb, 0.0, 2.0}, G = {1.0, 0.0, 0.0}, Pt = {0.0, 1.0, 0.0}, Pb = {0.0, 0.0, 1.0},
            {A, B, C} = comb([{-J / 2, comb([{-2, R}, {4 * Mt, Pb}, {4 * Mb, Pt}, {-2 * Mt * Mb, G}])}, {-Iu, comb([{2, R}, {2 * Mt, Sx}, {-4 * (Mt + Mb), Pt}])},
                              {-Iv, comb([{2, R}, {2 * Mb, T}, {-4 * (Mt + Mb), Pb}])}, {Iuv, comb([{1, R}, {Mt * Mb, G}])}, {Iuu * Mt, Sx}, {Ivv * Mb, T}]),
            Tq = Mt * Mt - P, Bq = P - Mb * Mb, X = fun(XY, Xq, Yq) -> -XY + Xq * Yq / S end, Y = P - Mt * Mb,
            Tr = 2 * X(P, Bq, Tq) + 3 * Y, Tt = Mb * X(Mt * Mt, Tq, Tq) + Mt * X(P, Tq, Bq), Tb = Mb * X(P, Bq, Tq) + Mt * X(Mb * Mb, Bq, Bq),
            (A - Li - 1 + Fields + (B * Tt + C * Tb) / Tr) / 2
    end.

%% between the zeros of M(u), above the threshold of the pair; the decay t -> b W has none
middle(S, M1, M2) when S > (abs(M1) + M2) * (abs(M1) + M2) -> X = (S + M1 * M1 - M2 * M2) / (2 * S), math:log(X / (1 - X));
middle(_, _, _) -> 0.0.

%% {u, 1 - u, du}
path(N, T0) ->
    [begin
         H = math:tanh((T - T0) / 3), E = cexp({-T, -0.6 * H}), D = cadd({1.0, 0.0}, E), U = cdiv({1.0, 0.0}, D), V = cdiv(E, D),
         {U, V, sc(W, cmul({1.0, 0.2 * (1 - H * H)}, cmul(U, V)))}
     end || J <- lists:seq(-24, 23), {T, W} <- gauss(N, 2.0 * J, 2.0 * J + 2)].

%% - 1/2 [m1^2 I(p1) + m2^2 I(p2) - 2 p1.p2 int du I(u p1 + (1 - u) p2)], I(p) = int d^3k / w / (p.k)^2 / (2 pi) below E
soft(S, M1, M2, E, N) -> Q = math:sqrt(S), E1 = (S + M1 * M1 - M2 * M2) / 2 / Q, soft({E1, Q - E1}, (S - M1 * M1 - M2 * M2) / 2, M1, M2, E, N).
soft({E1, E2}, P, M1, M2, E, N) ->
    L = math:log(4 * E * E),
    I = lists:sum([begin U = 1 / (1 + math:exp(-T)), V = 1 / (1 + math:exp(T)), W * U * V * eikonal(U * E1 + V * E2, U * U * M1 * M1 + V * V * M2 * M2 + 2 * U * V * P, L) end
                   || J <- lists:seq(-24, 23), {T, W} <- gauss(N, 2.0 * J, 2.0 * J + 2)]),
    -(M1 * M1 * eikonal(E1, M1 * M1, L) + M2 * M2 * eikonal(E2, M2 * M2, L) - 2 * P * I) / 2.
eikonal(En, M2, L) ->
    X = math:sqrt(max(0.0, En * En - M2)) / En, (L + case X < 1.0e-6 of true -> -2.0; false -> math:log(M2 / (En * En * (1 + X) * (1 + X))) / X end) / M2.

%% over the pair's mass^2 Sp and the angle in its rest frame
hard(K0, S, M0, M2, E, N) ->
    {K, M1} = flip(K0, M0), Tr = terms(K, M1, M2, S), Min = (M0 + M2) * (M0 + M2), Mid = (S + Min) / 2,
    Low = [{Min * math:exp(X * X), W * 2 * X * Min * math:exp(X * X)} || {A, B} <- panels(0.0, math:sqrt(math:log(Mid / Min)), 3), {X, W} <- gauss(N, A, B)],
    High = [{S - math:exp(X), W * math:exp(X)} || {A, B} <- panels(math:log(2 * E * math:sqrt(S)), math:log(S - Mid), 6), {X, W} <- gauss(N, A, B)],
    lists:sum([W * (S - Sp) * kallen(Sp, M1 * M1, M2 * M2) / Sp * angle(Tr, S, Sp, M0, M2, N) || {Sp, W} <- Low ++ High]) / (32 * ?PI * S * born(K0, S, M0, M2)).

angle(Tr, S, Sp, M1, M2, N) ->
    R = math:sqrt(Sp), E1 = (Sp + M1 * M1 - M2 * M2) / 2 / R, P = kallen(Sp, M1 * M1, M2 * M2) / 2 / R, W = (S - Sp) / 2 / R, Z = (Sp - M1 * M1 - M2 * M2) / 2,
    % half of the sphere at each quark; 2 p.k = 2 w (e - p c)
    H = fun(En, M, F) -> lists:sum([We * math:exp(X) / P * F(2 * W * math:exp(X)) || {A, B} <- panels(math:log(M * M / (En + P)), math:log(En), 2), {X, We} <- gauss(N, A, B)]) end,
    (H(E1, M1, fun(X) -> value(Tr, X, S - Sp - X, Z) end) + H(R - E1, M2, fun(Y) -> value(Tr, S - Sp - Y, Y, Z) end)) / 2.

value(Tr, X, Y, Z) -> lists:sum([lists:sum([C * power(X, A) * power(Y, B) * power(Z, D) || {{A, B, D}, C} <- L]) / power(X, I) / power(Y, J) || {{I, J}, L} <- Tr]).
power(_, 0) -> 1.0;
power(X, N) -> X * power(X, N - 1).

%% the gluon at q1 over 2 p1.k and at q2 over 2 p2.k: [{Powers of both in the denominator, polynomial}]
terms(K, M1, M2, S) ->
    One = [{1, [al, p1]}, {1, [al, k]}, {M1, [al]}], Two = [{-1, [p2, al]}, {-1, [k, al]}, {M2, [al]}], P = [p1, p2, k],
    G = case K of s -> [{1.0, [], []}]; v -> [{-1.0, [mu], [mu]} | [{1 / S, [A], [B]} || A <- P, B <- P]] end,
    Put = fun({1, 0}, L, Gm) -> L ++ Gm; ({0, 1}, L, Gm) -> Gm ++ L end, D = [{{1, 0}, One}, {{0, 1}, Two}],
    [{{I + I1, J + J1},
      polynomial([{-Cg * Ca * Cb * C1 * C2, L} || {Cg, Ga, Gb} <- G, {Ca, La} <- X, {Cb, Lb} <- Y, {C1, L1} <- [{1, [p1]}, {M1, []}], {C2, L2} <- [{1, [p2]}, {-M2, []}],
                                                  L <- [L1 ++ Put({I, J}, La, Ga) ++ L2 ++ lists:reverse(Put({I1, J1}, Lb, Gb))], length(L) rem 2 =:= 0], M1 * M1, M2 * M2)}
     || {{I, J}, X} <- D, {{I1, J1}, Y} <- D].

polynomial(L, S1, S2) ->
    Dot = fun({p1, p1}, {C, E}) -> {C * S1, E};
             ({p2, p2}, {C, E}) -> {C * S2, E};
             ({k, k}, {_, E}) -> {0.0, E};
             ({k, p1}, {C, {X, Y, Z}}) -> {C / 2, {X + 1, Y, Z}};
             ({k, p2}, {C, {X, Y, Z}}) -> {C / 2, {X, Y + 1, Z}};
             ({p1, p2}, {C, {X, Y, Z}}) -> {C, {X, Y, Z + 1}}
          end,
    maps:to_list(lists:foldl(fun({C, G}, Acc) ->
                                     maps:fold(fun({D, Dots, []}, Cf, Acc1) ->
                                                       {Cx, Key} = lists:foldl(Dot, {C * Cf * math:pow(4, D), {0, 0, 0}}, Dots), maps:update_with(Key, fun(Y) -> Y + Cx end, Cx, Acc1)
                                               end, Acc, trace(G))
                             end, #{}, L)).
trace(G) -> cached({trace, G}, fun() -> pq_dirac:trace([case X of al -> {idx, al}; mu -> {idx, mu}; _ -> {vec, X} end || X <- G]) end).

%% t -> b W for a W of mass Mw and no width, in units of CF alpha_s / pi, gluons of any energy: the same vertex with pt = - p2, the soft cut E = 1e-8 MW^2 / mt
%% in the rest frame of W and gluon, and the hard part over the mass^2 X of both, whose spectrum is that printed in arXiv:hep-ph/0610268
-spec top(float(), float(), float()) -> float().
top(Mt, Mb, Mw) ->
    S = Mw * Mw, T = Mt * Mt, B = Mb * Mb, E = 1.0e-8 * S / Mt, R = 2 * Mw, [Sv, Sa] = [spins(K, S, Mb, Mt) || K <- [v, a]],
    Virtual = (Sv * virtual(v, S, Mb, Mt, 24) + Sa * virtual(a, S, Mb, Mt, 24)) / (Sv + Sa), Soft = soft({(T - B - S) / R, (S + T - B) / R}, (T + B - S) / 2, Mb, Mt, E, 24),
    G = fun(X) -> kallen(X, T, B) / 6 * ((T - B) * (T - B) + X * (T + B) - 2 * X * X) end, Max = (Mt - Mb) * (Mt - Mb), Half = (Max - S) / 2,
    % in logarithms of the distance to both ends; the upper one has a step of width mt mb
    Nodes = [{S + math:exp(Y), W * math:exp(Y)} || {A, C} <- panels(math:log(E * R), math:log(Half), 12), {Y, W} <- gauss(24, A, C)]
        ++ [{Max - math:exp(Y), W * math:exp(Y)} || {A, C} <- panels(math:log(1.0e-12 * Half), math:log(Half), 12), {Y, W} <- gauss(24, A, C)],
    Hard = lists:sum([begin
                          K = kallen(X, T, B), Lg = 2 * math:log((T + B - X + K) / (2 * Mt * Mb)),
                          W * (G(X) / (X - S) * (Lg * (T + B - X) / K - 2) + (2 / X * K * (X * (T + B) - 2 * X * X - X * S - S * S)
                                                                               - ((T + B) * (T + B) - (T + B) * (3.5 * X + 1.5 * S) + 2 * X * X + X * S + S * S) * Lg) / 6)
                      end || {X, W} <- Nodes]) / G(S),
    Virtual + Soft + Hard.

panels(A, B, N) -> [{A + (B - A) * I / N, A + (B - A) * (I + 1) / N} || I <- lists:seq(0, N - 1)].
gauss(N, A, B) -> [{(A + B) / 2 + (B - A) / 2 * T, (B - A) / 2 * W} || {T, W} <- cached({gauss, N}, fun() -> pq_top_gluon:legendre(N) end)].
cached(K, F) -> case get({?MODULE, K}) of undefined -> V = F(), put({?MODULE, K}, V), V; V -> V end.
sums([H | T]) -> lists:foldl(fun(A, B) -> lists:zipwith(fun(X, Y) -> X + Y end, A, B) end, H, T).
kallen(S, A, B) -> D = S - A - B, math:sqrt(max(0.0, D * D - 4 * A * B)).
comb(L) -> lists:foldl(fun({K, {A, B, C}}, {X, Y, Z}) -> {X + K * A, Y + K * B, Z + K * C} end, {0.0, 0.0, 0.0}, L).

cadd({A, B}, {C, D}) -> {A + C, B + D}.
sc(K, {A, B}) -> {K * A, K * B}.
cmul({A, B}, {C, D}) -> {A * C - B * D, A * D + B * C}.
cdiv(A, {C, D}) -> N = C * C + D * D, cmul(A, {C / N, -D / N}).
cexp({A, B}) -> E = math:exp(A), {E * math:cos(B), E * math:sin(B)}.
clog({A, B}) -> {math:log(A * A + B * B) / 2, math:atan2(B, A)}.
