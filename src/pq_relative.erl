%% Relative motion (request from satellite-swarm-eagents, math inventory area 8; phase M2): the chief's RTN frame and
%% its rate, Cartesian <-> RTN and curvilinear relative states, Hill-Clohessy-Wiltshire propagation, projected circular
%% orbits and helix targets, the centres of the relative motion, and the Schweighart-Sedwick J2 equations (propagated
%% by an exact 6x6 matrix exponential). The same conventions as swarm_relative and swarm_formation, with mu given.
%%
%% RTN: R = r/|r|, N = (r x v)/|r x v|, T = N x R; the frame turns at w = |r x v| / r^2 about N; relative velocities are
%% as seen in the turning frame: rho' = dv - w x rho. HCW (n the mean motion):
%%   x'' - 2n y' - 3n^2 x = 0,  y'' + 2n x' = 0,  z'' + n^2 z = 0.
%% Schweighart-Sedwick (S. A. Schweighart, R. J. Sedwick, J. Guid. Control Dyn. 25 (2002) 1073), the linearised J2
%% model about a circular reference orbit of radius r and inclination i:
%%   s = 3 J2 Re^2 / (8 r^2) (1 + 3 cos 2i),  c = sqrt(1 + s),
%%   x'' - 2 (n c) y' - (5c^2 - 2) n^2 x = 0,  y'' + 2 (n c) x' = 0,  z'' + q^2 z = 0 with q = n c
%% (the cross-track equation without its forcing term: the model's z frequency to first order).
-module(pq_relative).
-export([frame/2, rate/2, mean_motion/2, to_rtn/2, from_rtn/3, curv_pos/2, to_curv/3, to_curv/4, from_curv/4, hcw/3, pco/5,
         centres/2, target/3, drift/2, ss_coefficients/5, ss_matrix/2, propagate_linear/3, expm/2]).

frame(Rc, Vc) ->
    Ur = pq_vec3:unit(Rc),
    Un = pq_vec3:unit(pq_vec3:cross(Rc, Vc)),
    {Ur, pq_vec3:cross(Un, Ur), Un}.

rate(Rc, Vc) -> R = pq_vec3:norm(Rc), pq_vec3:norm(pq_vec3:cross(Rc, Vc)) / (R * R).

mean_motion(Mu, {Rc, Vc}) -> pq_kepler:mean_motion(Mu, {Rc, Vc}).

%% the deputy relative to the chief: {Rho, RhoDot} in RTN, RhoDot as seen in the turning frame
to_rtn({Rc, Vc}, {Rd, Vd}) ->
    {Ur, Ut, Un} = frame(Rc, Vc),
    W = rate(Rc, Vc),
    Dr = pq_vec3:sub(Rd, Rc), Dv = pq_vec3:sub(Vd, Vc),
    {X, Y, Z} = {pq_vec3:dot(Dr, Ur), pq_vec3:dot(Dr, Ut), pq_vec3:dot(Dr, Un)},
    {Vx, Vy, Vz} = {pq_vec3:dot(Dv, Ur), pq_vec3:dot(Dv, Ut), pq_vec3:dot(Dv, Un)},
    {{X, Y, Z}, {Vx + W * Y, Vy - W * X, Vz}}.

%% the inverse
from_rtn({Rc, Vc}, {X, Y, Z}, {Xd, Yd, Zd}) ->
    {Ur, Ut, Un} = frame(Rc, Vc),
    W = rate(Rc, Vc),
    Comb = fun(A, B, C) -> pq_vec3:add(pq_vec3:add(pq_vec3:scale(A, Ur), pq_vec3:scale(B, Ut)), pq_vec3:scale(C, Un)) end,
    {pq_vec3:add(Rc, Comb(X, Y, Z)), pq_vec3:add(Vc, Comb(Xd - W * Y, Yd + W * X, Zd))}.

%% curvilinear position: {radial difference, arc length along the chief's orbit, arc length across it}
curv_pos({Rc, Vc}, {Rd, _}) ->
    {Ur, Ut, Un} = frame(Rc, Vc),
    Rcn = pq_vec3:norm(Rc), Rdn = pq_vec3:norm(Rd),
    Phi = math:atan2(pq_vec3:dot(Rd, Ut), pq_vec3:dot(Rd, Ur)),
    Beta = math:asin(max(-1.0, min(1.0, pq_vec3:dot(Rd, Un) / Rdn))),
    {Rdn - Rcn, Rcn * Phi, Rcn * Beta}.

%% {position, velocity} in curvilinear coordinates, the velocity by a central difference of two-body motion over H s
%% (default 0.5 s, as swarm_relative:to_curv/2)
to_curv(Mu, Chief, Dep) -> to_curv(Mu, Chief, Dep, 0.5).
to_curv(Mu, Chief, Dep, H) ->
    P = fun(S, T) -> {ok, R, V, _} = pq_kepler:propagate(Mu, element(1, S), element(2, S), T), {R, V} end,
    P0 = curv_pos(Chief, Dep),
    Pp = curv_pos(P(Chief, H), P(Dep, H)),
    Pm = curv_pos(P(Chief, -H), P(Dep, -H)),
    {P0, pq_vec3:scale(1 / (2 * H), pq_vec3:sub(Pp, Pm))}.

%% the deputy's inertial state from curvilinear coordinates: the chief's orbit point Y metres along, then the radial
%% and cross-track offsets and the relative velocity in that point's frame
from_curv(Mu, {Rc, Vc}, {X, Y, Z}, {Xd, Yd, Zd}) ->
    V = pq_vec3:norm(Vc),
    {ok, R1, V1, _} = pq_kepler:propagate(Mu, Rc, Vc, Y / V),
    from_rtn({R1, V1}, {X, 0.0, Z}, {Xd, Yd, Zd}).

%% Clohessy-Wiltshire: the relative state T seconds later
hcw(N, {{X0, Y0, Z0}, {Xd0, Yd0, Zd0}}, T) ->
    S = math:sin(N * T), C = math:cos(N * T),
    X = (4 - 3 * C) * X0 + S / N * Xd0 + 2 / N * (1 - C) * Yd0,
    Y = 6 * (S - N * T) * X0 + Y0 - 2 / N * (1 - C) * Xd0 + (4 * S - 3 * N * T) / N * Yd0,
    Z = C * Z0 + S / N * Zd0,
    Xd = 3 * N * S * X0 + C * Xd0 + 2 * S * Yd0,
    Yd = 6 * N * (C - 1) * X0 - 2 * S * Xd0 + (4 * C - 3) * Yd0,
    Zd = -N * S * Z0 + C * Zd0,
    {{X, Y, Z}, {Xd, Yd, Zd}}.

%% a projected circular orbit: along-track place Yc, radius Rho, phase Alpha, at time T
pco(N, Yc, Rho, Alpha, T) ->
    Th = N * T + Alpha,
    C = math:cos(Th), S = math:sin(Th),
    {{Rho / 2 * C, Yc - Rho * S, Rho * C}, {-Rho / 2 * N * S, -Rho * N * C, -Rho * N * S}}.

%% {x_c, y_c}: the radial offset of the mean relative orbit (its drift) and the along-track centre
centres(N, {{X, Y, _}, {Xd, Yd, _}}) -> {4 * X + 2 * Yd / N, Y - 2 * Xd / N}.

%% a helix target (swarm_formation:target/3): in-plane ellipse (Rho, Alpha) about Yc, cross-track (rho_z, beta)
target(N, #{yc := Yc, rho := Rho, alpha := A} = M, T) ->
    Th = N * T + A,
    Rz = maps:get(rho_z, M, Rho),
    Tz = N * T + maps:get(beta, M, A),
    {{Rho / 2 * math:cos(Th), Yc - Rho * math:sin(Th), Rz * math:cos(Tz)},
     {-Rho / 2 * N * math:sin(Th), -Rho * N * math:cos(Th), -Rz * N * math:sin(Tz)}}.

%% the along-track drift rate of a relative orbit (m/s): -(3/2) n x_c (from HCW's secular term)
drift(N, Rel) -> {Xc, _} = centres(N, Rel), -1.5 * N * Xc.

%%% Schweighart-Sedwick

%% {n, c, q} for a circular reference orbit of radius R and inclination I
ss_coefficients(Mu, Re, J2, R, I) ->
    N = math:sqrt(Mu / (R * R * R)),
    S = 3 * J2 * Re * Re / (8 * R * R) * (1 + 3 * math:cos(2 * I)),
    C = math:sqrt(1 + S),
    {N, C, N * C}.

%% the 6x6 system matrix A (state [x, y, z, x', y', z']) of the model with these coefficients
ss_matrix({N, C, Q}, _) ->
    {{0.0, 0.0, 0.0, 1.0, 0.0, 0.0},
     {0.0, 0.0, 0.0, 0.0, 1.0, 0.0},
     {0.0, 0.0, 0.0, 0.0, 0.0, 1.0},
     {(5 * C * C - 2) * N * N, 0.0, 0.0, 0.0, 2 * N * C, 0.0},
     {0.0, 0.0, 0.0, -2 * N * C, 0.0, 0.0},
     {0.0, 0.0, -Q * Q, 0.0, 0.0, 0.0}}.

%% the relative state T seconds later under X' = A X: expm(A T) X0; state {{x, y, z}, {x', y', z'}}
propagate_linear(A, {{X, Y, Z}, {Xd, Yd, Zd}}, T) ->
    E = expm(A, T),
    V = [X, Y, Z, Xd, Yd, Zd],
    [A1, A2, A3, A4, A5, A6] = [lists:sum([Mij * Vj || {Mij, Vj} <- lists:zip(tuple_to_list(element(I, E)), V)]) || I <- lists:seq(1, 6)],
    {{A1, A2, A3}, {A4, A5, A6}}.

%% exp(A T) for a square matrix (tuple of row tuples): scaling and squaring with a Taylor series
expm(A, T) ->
    N = tuple_size(A),
    Norm = lists:max([lists:sum([abs(X) * abs(T) || X <- tuple_to_list(element(I, A))]) || I <- lists:seq(1, N)]),
    S = max(0, ceil(math:log2(max(Norm, 1.0e-300))) + 1),
    B = mmap(fun(X) -> X * T / math:pow(2, S) end, A),
    E = taylor(B, N),
    lists:foldl(fun(_, M) -> mm(M, M) end, E, lists:seq(1, S)).

taylor(B, N) ->
    I = ident(N),
    {Sum, _} = lists:foldl(fun(K, {Acc, Term}) ->
                                   T1 = mmap(fun(X) -> X / K end, mm(Term, B)),
                                   {madd(Acc, T1), T1}
                           end, {I, I}, lists:seq(1, 20)),
    Sum.

ident(N) -> list_to_tuple([list_to_tuple([case I of J -> 1.0; _ -> 0.0 end || J <- lists:seq(1, N)]) || I <- lists:seq(1, N)]).
mmap(F, M) -> list_to_tuple([list_to_tuple([F(X) || X <- tuple_to_list(R)]) || R <- tuple_to_list(M)]).
madd(A, B) -> list_to_tuple([list_to_tuple([X + Y || {X, Y} <- lists:zip(tuple_to_list(Ra), tuple_to_list(Rb))])
                             || {Ra, Rb} <- lists:zip(tuple_to_list(A), tuple_to_list(B))]).
mm(A, B) ->
    N = tuple_size(A),
    list_to_tuple([list_to_tuple([lists:sum([element(K, element(I, A)) * element(J, element(K, B)) || K <- lists:seq(1, N)])
                                  || J <- lists:seq(1, N)]) || I <- lists:seq(1, N)]).
