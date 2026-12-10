%% Closest approach and screening (request from satellite-swarm-eagents, math inventory area 11; phase M2): the least
%% distance of two linear motions in closed form, the closest approach of two trajectories (samples, every local
%% minimum refined by golden-section search), local minima of samples, and the radial band (perigee and apogee radii)
%% of an orbit for the screening's filter. The algorithms of swarm_conjunction and swarm_screen, generic in the motion.
-module(pq_approach).
-export([segments_min/4, segments_tmin/4, local_minima/1, closest/5, radial_band/3, cells/3]).

%% the least distance of two points moving uniformly from A0 to A1 and B0 to B1 over the same step: the minimum of the
%% quadratic |D0 + t W|^2 on [0, 1], at t = clamp(-D0.W / W.W)
segments_min(A0, A1, B0, B1) ->
    {_, D} = segments_tmin(A0, A1, B0, B1),
    D.

segments_tmin(A0, A1, B0, B1) ->
    D0 = pq_vec3:sub(A0, B0),
    W = pq_vec3:sub(pq_vec3:sub(A1, A0), pq_vec3:sub(B1, B0)),
    Ww = pq_vec3:dot(W, W),
    T = case Ww > 0.0 of true -> max(0.0, min(1.0, -pq_vec3:dot(D0, W) / Ww)); false -> 0.0 end,
    {T, pq_vec3:norm(pq_vec3:add(D0, pq_vec3:scale(T, W)))}.

%% the local minima of [{T, D}] (an end counts when it is lower than its neighbour)
local_minima([_] = L) -> L;
local_minima([{_, D0} = F, {_, D1} | _] = L) -> [F || D0 =< D1] ++ inner(L).
inner([{_, A}, {_, B} = M, {_, C} = N | Rest]) when B =< A, B =< C -> [M | inner([M, N | Rest])];
inner([_, M, N | Rest]) -> inner([M, N | Rest]);
inner([{_, A}, {_, B} = L]) when B =< A -> [L];
inner(_) -> [].

%% the closest approach of a distance function D(T) over [From, To]: samples every Step, each local minimum refined by
%% golden-section search within a sample on each side (Opts: golden_iter, default 40; refine_below, default infinity:
%% refine only minima below it). #{tca => T, miss => D}
closest(D, From, To, Step, Opts) ->
    K = max(2, ceil((To - From) / Step)),
    H = (To - From) / K,
    Samples = [{From + H * I, D(From + H * I)} || I <- lists:seq(0, K)],
    Below = maps:get(refine_below, Opts, infinity),
    Iter = maps:get(golden_iter, Opts, 40),
    Refined = [pq_roots:golden_min(D, max(From, T - H), min(To, T + H), #{iter => Iter})
               || {T, Dm} <- local_minima(Samples), Below =:= infinity orelse Dm < Below],
    {Tca, Miss} = lists:foldl(fun({T, Dm}, {_, Best}) when Dm < Best -> {T, Dm}; (_, Acc) -> Acc end,
                              hd(lists:keysort(2, Samples)), Refined),
    #{tca => Tca, miss => Miss}.

%% {perigee radius, apogee radius} of the orbit through {R, V} (apogee infinity for an unbound orbit, whose radii are
%% all beyond the perigee)
radial_band(Mu, R, V) ->
    Rn = pq_vec3:norm(R),
    E = pq_vec3:dot(V, V) / 2 - Mu / Rn,
    Hm = pq_vec3:norm(pq_vec3:cross(R, V)),
    case E < 0 of
        true ->
            A = -Mu / (2 * E),
            Ecc = math:sqrt(max(0.0, 1 + 2 * E * Hm * Hm / (Mu * Mu))),
            {A * (1 - Ecc), A * (1 + Ecc)};
        false ->
            Ecc = math:sqrt(1 + 2 * E * Hm * Hm / (Mu * Mu)),
            {Hm * Hm / (Mu * (1 + Ecc)), infinity}
    end.

%% the grid cells a segment from P0 to P1 touches, widened by Margin (cubes of side Cell): spatial hashing for screening
cells({Xa, Ya, Za}, {Xb, Yb, Zb}, {Cell, Margin}) ->
    Lo = fun(P, Q) -> floor((min(P, Q) - Margin) / Cell) end,
    Hi = fun(P, Q) -> floor((max(P, Q) + Margin) / Cell) end,
    [{I, J, L} || I <- lists:seq(Lo(Xa, Xb), Hi(Xa, Xb)), J <- lists:seq(Lo(Ya, Yb), Hi(Ya, Yb)),
                  L <- lists:seq(Lo(Za, Zb), Hi(Za, Zb))].
