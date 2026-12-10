%% Collision probability (request from satellite-swarm-eagents, math inventory area 10; phase M3): the encounter plane,
%% the probability as the 2-D Gaussian integral over the hard-body disc (Foster's formulation, computed accurately by
%% quadrature), the small-body approximation swarm_pc:pc/5 uses (the density at the miss times the disc's area), the
%% miss that brings the probability under a threshold, and covariances from RTN sigmas.
%% (J. L. Foster, H. S. Estes, NASA JSC-25898 (1992); S. Alfano, Adv. Astronaut. Sci. 120 (2005); F. K. Chan,
%% Spacecraft Collision Probability, Aerospace Press 2008.)
-module(pq_pc).
-export([plane/3, pc/4, pc/5, pc_approx/4, pc_plane/2, pc_plane/3, pc_approx_plane/2, required_miss/3, cov_rtn/2,
         combined/2]).

%% the encounter plane at the closest approach: {{M1, M2}, {{C11, C12}, {C21, C22}}}, the miss (B relative to A) and the
%% combined covariance (3x3, list of rows) projected on the plane perpendicular to the relative velocity
plane({Ra, Va}, {Rb, Vb}, Cov) ->
    Miss = pq_vec3:sub(Rb, Ra),
    U = pq_vec3:unit(pq_vec3:sub(Vb, Va)),
    Perp = pq_vec3:sub(Miss, pq_vec3:scale(pq_vec3:dot(Miss, U), U)),
    E1 = case pq_vec3:norm(Perp) > 1.0e-9 of
             true -> pq_vec3:unit(Perp);
             false -> pq_vec3:unit(pq_vec3:cross(U, case abs(element(3, U)) < 0.9 of true -> {0.0, 0.0, 1.0}; false -> {1.0, 0.0, 0.0} end))
         end,
    E2 = pq_vec3:cross(U, E1),
    Q = fun(A, B) -> pq_vec3:dot(A, mul(Cov, B)) end,
    {{pq_vec3:dot(Miss, E1), pq_vec3:dot(Miss, E2)}, {{Q(E1, E1), Q(E1, E2)}, {Q(E2, E1), Q(E2, E2)}}}.

%% the probability: the 2-D Gaussian of the plane integrated over the disc of radius Hbr about the origin, by
%% Gauss-Legendre quadrature in polar coordinates (Opts: n => points per dimension, default 48)
pc(A, B, Cov, Hbr) -> pc(A, B, Cov, Hbr, #{}).
pc(A, B, Cov, Hbr, Opts) ->
    {Miss, C2} = plane(A, B, Cov),
    pc_plane({Miss, C2}, Hbr, Opts).

%% the same from the encounter plane's {miss, covariance} (plane/3's result, or a plane you compute)
pc_plane(Plane, Hbr) -> pc_plane(Plane, Hbr, #{}).
pc_plane({{M1, M2}, {{A11, A12}, {_, A22}}}, Hbr, Opts) ->
    Det = A11 * A22 - A12 * A12,
    case Det =< 1.0e-24 of
        true -> case math:sqrt(M1 * M1 + M2 * M2) < Hbr of true -> 1.0; false -> 0.0 end;
        false ->
            N = maps:get(n, Opts, 48),
            {Xs, Ws} = gauss_legendre(N),
            % r in [0, Hbr], theta in [0, 2 pi] (the Jacobian r); the angles' cos and sin once, the quadratic form's
            % coefficients scaled once: exp(-Q/2) = exp(-(a dx^2 + b dx dy + c dy^2))
            Ca = A22 / (2 * Det), Cb = -A12 / Det, Cc = A11 / (2 * Det),
            Angles = [{Wt, math:cos(Th), math:sin(Th)} || {Xt, Wt} <- lists:zip(Xs, Ws), Th <- [math:pi() * (Xt + 1)]],
            S0 = lists:foldl(fun({Xr, Wr}, Acc) ->
                                     R = Hbr * (Xr + 1) / 2,
                                     Ring = lists:foldl(fun({Wt, C, Sn}, A) ->
                                                                Dx = R * C - M1, Dy = R * Sn - M2,
                                                                A + Wt * math:exp(-(Ca * Dx * Dx + Cb * Dx * Dy + Cc * Dy * Dy))
                                                        end, 0.0, Angles),
                                     Acc + Wr * R * Ring
                             end, 0.0, lists:zip(Xs, Ws)),
            S = S0 / (2 * math:pi() * math:sqrt(Det)),
            min(1.0, S * (Hbr / 2) * math:pi())
    end.

%% swarm_pc:pc/5's approximation: Hbr^2 / (2 sqrt det) exp(-Q/2), the density at the miss times pi Hbr^2
pc_approx(A, B, Cov, Hbr) ->
    case plane(A, B, Cov) of
        {_, {{A11, A12}, {_, A22}}} when A11 * A22 - A12 * A12 =< 1.0e-12 ->
            % a degenerate plane: the full 3-D miss decides
            case pq_vec3:norm(pq_vec3:sub(element(1, B), element(1, A))) < Hbr of true -> 1.0; false -> 0.0 end;
        Plane -> pc_approx_plane(Plane, Hbr, #{})
    end.

%% the approximation from the encounter plane's {miss, covariance} (a degenerate plane: 1 when the miss is inside Hbr)
pc_approx_plane(Plane, Hbr) -> pc_approx_plane(Plane, Hbr, #{}).
pc_approx_plane({{M1, M2}, {{A11, A12}, {_, A22}}}, Hbr, _Opts) ->
    Det = A11 * A22 - A12 * A12,
    case Det =< 1.0e-12 of
        true -> case math:sqrt(M1 * M1 + M2 * M2) < Hbr of true -> 1.0; false -> 0.0 end;
        false ->
            Q = (A22 * M1 * M1 - 2 * A12 * M1 * M2 + A11 * M2 * M2) / Det,
            min(1.0, Hbr * Hbr / (2 * math:sqrt(Det)) * math:exp(-Q / 2))
    end.

%% the least miss for which the approximation's probability is at most Thr in any direction of the plane (the worst
%% along the covariance's major axis): s1 sqrt(2 ln(Hbr^2 / (2 s1 s2 Thr)))
required_miss({{A11, A12}, {_, A22}}, Hbr, Thr) ->
    Tr = A11 + A22, Det = A11 * A22 - A12 * A12,
    L1 = Tr / 2 + math:sqrt(max(0.0, Tr * Tr / 4 - Det)),
    L2 = max(1.0e-12, Tr / 2 - math:sqrt(max(0.0, Tr * Tr / 4 - Det))),
    Arg = Hbr * Hbr / (2 * math:sqrt(L1 * L2) * Thr),
    case Arg =< 1.0 of
        true -> 0.0;
        false -> math:sqrt(L1) * math:sqrt(2 * math:log(Arg))
    end.

%% a diagonal covariance in a body's RTN frame ({Sr, St, Sn}, 1-sigma), in the inertial frame: sum s_i^2 u_i u_i'
cov_rtn({R, V}, {Sr, St, Sn}) ->
    {Ur, Ut, Un} = pq_relative:frame(R, V),
    lists:foldl(fun({S, U}, Acc) -> combined(Acc, outer(S * S, U)) end, [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
                [{Sr, Ur}, {St, Ut}, {Sn, Un}]).

%% the sum of two covariances (independent errors)
combined(A, B) -> [[X + Y || {X, Y} <- lists:zip(Ra, Rb)] || {Ra, Rb} <- lists:zip(A, B)].

outer(K, {A, B, C}) -> [[K * A * A, K * A * B, K * A * C], [K * B * A, K * B * B, K * B * C], [K * C * A, K * C * B, K * C * C]].
mul(M, {X, Y, Z}) -> list_to_tuple([A * X + B * Y + C * Z || [A, B, C] <- M]).

%% Gauss-Legendre nodes and weights on [-1, 1] (Newton on P_n), computed once per N and kept in persistent_term
gauss_legendre(N) ->
    Key = {?MODULE, gauss_legendre, N},
    case persistent_term:get(Key, undefined) of
        undefined -> Nw = gauss_legendre_nodes(N), persistent_term:put(Key, Nw), Nw;
        Nw -> Nw
    end.

gauss_legendre_nodes(N) ->
    Nodes = [begin
                 X0 = math:cos(math:pi() * (I - 0.25) / (N + 0.5)),
                 X = newton_legendre(N, X0, 0),
                 {_, Dp} = legendre(N, X),
                 {X, 2 / ((1 - X * X) * Dp * Dp)}
             end || I <- lists:seq(1, N)],
    {[X || {X, _} <- Nodes], [W || {_, W} <- Nodes]}.

newton_legendre(_, X, 100) -> X;
newton_legendre(N, X, K) ->
    {P, Dp} = legendre(N, X),
    D = P / Dp,
    case abs(D) < 1.0e-16 of true -> X - D; false -> newton_legendre(N, X - D, K + 1) end.

legendre(N, X) ->
    {P, P1} = lists:foldl(fun(K, {Pk, Pk1}) -> {((2 * K - 1) * X * Pk - (K - 1) * Pk1) / K, Pk} end, {X, 1.0}, lists:seq(2, N)),
    {P, N * (X * P - P1) / (X * X - 1)}.
