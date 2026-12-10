%% Collision probability (request from satellite-swarm-eagents, math inventory area 10; phase M3): the encounter plane,
%% the probability as the 2-D Gaussian integral over the hard-body disc (Foster's formulation, computed accurately by
%% quadrature), the small-body approximation swarm_pc:pc/5 uses (the density at the miss times the disc's area), the
%% miss that brings the probability under a threshold, and covariances from RTN sigmas.
%% (J. L. Foster, H. S. Estes, NASA JSC-25898 (1992); S. Alfano, Adv. Astronaut. Sci. 120 (2005); F. K. Chan,
%% Spacecraft Collision Probability, Aerospace Press 2008.)
-module(pq_pc).
-export([plane/3, pc/4, pc/5, pc_approx/4, pc_plane/2, pc_plane/3, pc_approx_plane/2, required_miss/3, required_miss_exact/3,
         required_miss_exact/4, cov_rtn/2,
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

%% the probability: the 2-D Gaussian of the plane integrated over the disc of radius Hbr about the origin. In the
%% covariance's eigenframe (sigma1 >= sigma2, the miss (u, w)) the integral across the minor axis is closed:
%%   Pc = int_{-R}^{R} N(x; u, sigma1) [Phi((s(x) - w)/sigma2) - Phi((-s(x) - w)/sigma2)] dx,  s(x) = sqrt(R^2 - x^2)
%% (J. L. Foster, H. S. Estes, NASA JSC-25898 (1992); S. Alfano, Adv. Astronaut. Sci. 120 (2005)), the remaining 1-D
%% integral, with x = R sin(phi) (smooth at the disc's edge), by adaptive Gauss-Kronrod (7, 15) on pieces no wider than a
%% half of sigma1 / R, restricted to u +- 10 sigma1 (the rest is below 1e-22). Accurate for any ratio of R to the sigmas (a 2-D quadrature over the disc is not, when the Gaussian is narrow
%% against R). Opts: tol (relative, default 1e-12; the absolute error is at most 1e-35).
pc(A, B, Cov, Hbr) -> pc(A, B, Cov, Hbr, #{}).
pc(A, B, Cov, Hbr, Opts) ->
    {Miss, C2} = plane(A, B, Cov),
    pc_plane({Miss, C2}, Hbr, Opts).

%% the same from the encounter plane's {miss, covariance} (plane/3's result, or a plane you compute)
pc_plane(Plane, Hbr) -> pc_plane(Plane, Hbr, #{}).
pc_plane({{M1, M2}, C2}, Hbr, Opts) ->
    case eigen(C2) of
        degenerate -> case math:sqrt(M1 * M1 + M2 * M2) < Hbr of true -> 1.0; false -> 0.0 end;
        {S1, S2, {E1x, E1y}} ->
            U = M1 * E1x + M2 * E1y, W = -M1 * E1y + M2 * E1x,
            min(1.0, max(0.0, disc_integral(U, W, S1, S2, Hbr, maps:get(tol, Opts, 1.0e-12))))
    end.

%% {sigma1, sigma2, the major axis' unit vector} of a 2x2 covariance, or degenerate
eigen({{A11, A12}, {_, A22}}) ->
    Tr = A11 + A22, Det = A11 * A22 - A12 * A12,
    Disc = math:sqrt(max(0.0, (A11 - A22) * (A11 - A22) / 4 + A12 * A12)),
    L1 = Tr / 2 + Disc, L2 = max(0.0, Tr / 2 - Disc),
    case L1 =< 0.0 orelse Det =< 1.0e-24 * L1 * L1 of
        true -> degenerate;
        false ->
            E = case abs(A12) > 0.0 of
                    true -> N = math:sqrt(A12 * A12 + (L1 - A11) * (L1 - A11)), {A12 / N, (L1 - A11) / N};
                    false when A11 >= A22 -> {1.0, 0.0};
                    false -> {0.0, 1.0}
                end,
            {math:sqrt(L1), math:sqrt(L2), E}
    end.

disc_integral(U, W, S1, S2, R, Tol) ->
    Lo = max(-R, U - 10 * S1), Hi = min(R, U + 10 * S1),
    case Lo >= Hi of
        true -> 0.0;
        false ->
            % x = R sin(phi): dx = R cos(phi) dphi and s(x) = R cos(phi), smooth at the disc's edge
            F = fun(Phi) ->
                        Cp = R * math:cos(Phi), X = R * math:sin(Phi),
                        Z = (X - U) / S1,
                        Cp * math:exp(-Z * Z / 2) / (S1 * 2.5066282746310002) * normal_between((-Cp - W) / S2, (Cp - W) / S2)
                end,
            A = math:asin(max(-1.0, Lo / R)), B = math:asin(min(1.0, Hi / R)),
            % pieces no wider than half the Gaussian's width in phi at the disc's centre line
            K = max(1, min(2000, ceil((B - A) / min(0.25, S1 / (2 * R))))),
            H = (B - A) / K,
            Pieces = [{A + (I - 1) * H, A + I * H} || I <- lists:seq(1, K)],
            % the total's size first, so that a piece is accepted on an absolute error (Tol of the total, shared among
            % the pieces): a relative test alone never settles on pieces made of far tails, where erfc is denormal
            Est = abs(lists:sum([element(1, gk15(F, Pa, Pb)) || {Pa, Pb} <- Pieces])),
            % ... and never finer than 1e-35 in all: probabilities that small are computed, not resolved (their
            % integrands live in erfc's denormal range, where a relative test cannot settle)
            case Est == 0 of
                true -> 0.0;
                false -> lists:sum([gk_adaptive(F, Pa, Pb, max(Tol * Est, 1.0e-35) / K, 24) || {Pa, Pb} <- Pieces])
            end
    end.

%% P(A < Z < B) for a standard normal Z, without cancellation in the tails
normal_between(A, B) when A >= B -> 0.0;
normal_between(A, B) when A >= 0 -> 0.5 * (math:erfc(A / 1.4142135623730951) - math:erfc(B / 1.4142135623730951));
normal_between(A, B) when B =< 0 -> 0.5 * (math:erfc(-B / 1.4142135623730951) - math:erfc(-A / 1.4142135623730951));
normal_between(A, B) -> 1.0 - 0.5 * math:erfc(-A / 1.4142135623730951) - 0.5 * math:erfc(B / 1.4142135623730951).

%% adaptive Gauss-Kronrod (7, 15): split until |K15 - G7| =< Abs (halved with each split) or within 1e-14 of K15 itself
%% (rounding's limit; without it a first estimate that misses a narrow peak would force splitting to full depth), or
%% the depth runs out
gk_adaptive(F, A, B, Abs, Depth) ->
    {K, G} = gk15(F, A, B),
    case abs(K - G) =< Abs orelse abs(K - G) =< 1.0e-14 * abs(K) orelse Depth =:= 0 of
        true -> K;
        false -> M = (A + B) / 2, gk_adaptive(F, A, M, Abs / 2, Depth - 1) + gk_adaptive(F, M, B, Abs / 2, Depth - 1)
    end.

gk15(F, A, B) ->
    C = (A + B) / 2, H = (B - A) / 2,
    Xk = [0.991455371120812639, 0.949107912342758525, 0.864864423359769073, 0.741531185599394440,
          0.586087235467691130, 0.405845151377397167, 0.207784955007898468],
    Wk = [0.022935322010529225, 0.063092092629978553, 0.104790010322250184, 0.140653259715525919,
          0.169004726639267903, 0.190350578064785410, 0.204432940075298892],
    Wg = [0.129484966168869693, 0.279705391489276668, 0.381830050505118945],  % at Xk 2, 4, 6
    W0k = 0.209482141084727828, W0g = 0.417959183673469388,
    F0 = F(C),
    Pairs = [F(C - H * X) + F(C + H * X) || X <- Xk],
    K = W0k * F0 + lists:sum([W * P || {W, P} <- lists:zip(Wk, Pairs)]),
    G = W0g * F0 + lists:sum([W * P || {W, P} <- lists:zip(Wg, [lists:nth(2, Pairs), lists:nth(4, Pairs), lists:nth(6, Pairs)])]),
    {K * H, G * H}.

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

%% the exact required miss: the least D such that pc_plane =< Thr for every miss of length >= D, in any direction.
%% Along each ray from the origin Pc decreases with the miss (the Gaussian convolved with the disc is log-concave and
%% symmetric: Prekopa's theorem), so for a direction the boundary is found by doubling then bisection; D is the
%% largest over the directions. Opts directions: checked (default) takes the major axis, where Pc decays slowest, and
%% verifies the result in 8 more directions of the eigenframe's quadrant (theta in [0, pi/2] by symmetry), searching
%% only if one fails; search always searches (9 directions, golden section around the worst); major takes the major
%% axis alone.
%% 0.0 when even a zero miss gives Pc =< Thr; infinity when Thr =< 0 (never reached); a degenerate covariance gives
%% Hbr (Pc is then 1 inside the disc, 0 outside). Opts: rel (bisection, default 1e-10), tol (pc_plane's).
required_miss_exact(C2, Hbr, Thr) -> required_miss_exact(C2, Hbr, Thr, #{}).
required_miss_exact(_, _, Thr, _) when Thr =< 0 -> infinity;
required_miss_exact(C2, Hbr, Thr, Opts) ->
    case eigen(C2) of
        degenerate -> case Thr >= 1.0 of true -> 0.0; false -> float(Hbr) end;
        {_, S2, {Ex, Ey}} ->
            Pc = fun(D, Th) -> M1 = D * math:cos(Th), M2 = D * math:sin(Th),
                               pc_plane({{M1 * Ex - M2 * Ey, M1 * Ey + M2 * Ex}, C2}, Hbr, Opts) end,
            case Pc(0.0, 0.0) =< Thr of
                true -> 0.0;
                false ->
                    Rel = maps:get(rel, Opts, 1.0e-10),
                    D = fun(Th) -> ray_boundary(fun(X) -> Pc(X, Th) end, Thr, max(Hbr, S2), Rel) end,
                    Search = fun() ->
                            Ths = [math:pi() / 2 * I / 8 || I <- lists:seq(0, 8)],
                            Ds = [{D(Th), Th} || Th <- Ths],
                            {Dmax, Tmax} = lists:max(Ds),
                            case Tmax == 0.0 orelse Tmax == math:pi() / 2 of
                                true -> Dmax;
                                false ->
                                    Step = math:pi() / 16,
                                    {_, Dg} = pq_roots:golden_min(fun(Th) -> -D(Th) end, Tmax - Step, Tmax + Step, #{iter => 20}),
                                    max(Dmax, -Dg)
                            end
                             end,
                    case maps:get(directions, Opts, checked) of
                        major -> D(0.0);
                        search -> Search();
                        checked ->
                            % the major axis, then Pc at that miss in 8 more directions: the full search only if one
                            % of them exceeds Thr (never in 135 cases over sigma 1 .. 5000 m, ratios 0.2 .. 0.95)
                            D0 = D(0.0),
                            case lists:all(fun(I) -> Pc(D0, math:pi() / 2 * I / 8) =< Thr end, lists:seq(1, 8)) of
                                true -> D0;
                                false -> max(D0, Search())
                            end
                    end
            end
    end.

%% the miss where a decreasing Pc(d) crosses Thr (Pc(0) > Thr): double from D0 until Pc =< Thr, keeping the last miss
%% with Pc > Thr (0 at first) as the bracket's low end, then Brent's method on log Pc - log Thr to Rel of the miss
%% (log Pc is smooth along the ray; the result is moved to the side where Pc =< Thr)
ray_boundary(Pc, Thr, D0, Rel) ->
    {Lo, Hi} = grow_until(Pc, Thr, 0.0, D0, 0),
    G = fun(D) -> math:log(max(Pc(D), 1.0e-300)) - math:log(Thr) end,
    Tol = Rel * Hi,
    D = case pq_roots:brent(G, Lo, Hi, #{tol => Tol, max_iter => 100}) of
            {ok, X} -> X;
            _ -> Hi
        end,
    settle(Pc, Thr, D, Tol, 0).

%% the least step outward that keeps Pc =< Thr (Brent's root may sit a rounding on the wrong side)
settle(Pc, Thr, D, Tol, K) ->
    case Pc(D) =< Thr orelse K >= 60 of
        true -> D;
        false -> settle(Pc, Thr, D + Tol * math:pow(2, K), Tol, K + 1)
    end.

grow_until(Pc, Thr, Lo, D, K) ->
    case Pc(D) =< Thr orelse K >= 60 of
        true -> {Lo, D};
        false -> grow_until(Pc, Thr, D, 2 * D, K + 1)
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
