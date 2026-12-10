%% Two-body motion (request from satellite-swarm-eagents, math inventory area 2; phase M1): Stumpff functions,
%% propagation by universal variables, classical elements and back, energy, period, circular orbits. Float and pq_mp.
%%
%% Universal variables (H. D. Curtis, Orbital Mechanics for Engineering Students, 3.7; D. A. Vallado, Fundamentals of
%% Astrodynamics and Applications, 2.3): alpha = 2/r0 - v0^2/mu; chi solves Kepler's universal equation
%%   sqrt(mu) dt = r0 vr0 / sqrt(mu) chi^2 C(z) + (1 - alpha r0) chi^3 S(z) + r0 chi,   z = alpha chi^2
%% by Newton's method from chi0 = sqrt(mu) |alpha| dt; then
%%   f = 1 - chi^2 C / r0,  g = dt - chi^3 S / sqrt(mu),  fdot = sqrt(mu) / (r r0) (alpha chi^3 S - chi),
%%   gdot = 1 - chi^2 C / r,  r = f r0 + g v0,  v = fdot r0 + gdot v0;
%% S(z) = sum_k (-z)^k / (2k+3)!, C(z) = sum_k (-z)^k / (2k+2)! (closed forms with sin/cos or sinh/cosh, the series
%% near zero, where the closed forms cancel). The same steps as satellite-swarm-eagents' swarm_orbit, with mu given.
-module(pq_kepler).
-export([stumpff/1, stumpff_mp/2, propagate/4, propagate/5, propagate_mp/5, energy/3, period/2, circular/5,
         keplerian/3, from_keplerian/2, mean_motion/2]).

-define(MAX_ITER, 50).
-define(TOL, 1.0e-12).

%% {S(z), C(z)}: the series below |z| < 1e-6 (terms to z^2: error below 1e-20), else the closed forms
stumpff(Z) when abs(Z) < 1.0e-6 -> {1 / 6 - Z / 120 + Z * Z / 5040, 1 / 2 - Z / 24 + Z * Z / 720};
stumpff(Z) when Z > 0 ->
    Sq = math:sqrt(Z),
    {(Sq - math:sin(Sq)) / (Sq * Sq * Sq), (1.0 - math:cos(Sq)) / Z};
stumpff(Z) ->
    Sq = math:sqrt(-Z),
    {(math:sinh(Sq) - Sq) / (Sq * Sq * Sq), (math:cosh(Sq) - 1.0) / -Z}.

%% at P bits: the series, summed to the working precision (it converges for every z; for large |z| the closed forms
%% would be faster, but the series is exact in its terms and simple to certify)
stumpff_mp(Z0, P) ->
    W = P + 64 + ceil(abs(pq_mp:to_float(pq_mp:from(Z0, 64))) / 2),
    Z = pq_mp:from(Z0, W),
    Mz = pq_mp:neg(Z),
    Sum = fun(Start) ->
                  % sum_k (-z)^k / (2k + Start)!, Start = 3 (S) or 2 (C)
                  F0 = pq_mp:divide(pq_mp:from(1, W), pq_mp:from(fact(Start), W), W),
                  series(F0, Mz, Start, 0, F0, W)
          end,
    {pq_mp:from(Sum(3), P), pq_mp:from(Sum(2), P)}.

series(Term, Mz, Start, K, Acc, W) ->
    % next term: term * (-z) / ((2k + Start + 1)(2k + Start + 2))
    D = (2 * K + Start + 1) * (2 * K + Start + 2),
    T1 = pq_mp:divide(pq_mp:mul(Term, Mz, W), pq_mp:from(D, W), W),
    case pq_mp:to_float(T1) == 0.0 orelse small(T1, Acc, W) of
        true -> pq_mp:add(Acc, T1, W);
        false -> series(T1, Mz, Start, K + 1, pq_mp:add(Acc, T1, W), W)
    end.

small({mp, 0, _}, _, _) -> true;
small(T, Acc, W) ->
    case Acc of
        {mp, 0, _} -> false;
        _ -> mag(T) < mag(Acc) - W
    end.
mag({mp, M, E}) -> bitlen(abs(M)) + E.
bitlen(0) -> 0;
bitlen(N) -> length(integer_to_list(N, 2)).

%% the state after Dt seconds: {ok, R, V, Iterations} | {error, {no_convergence, N}}
propagate(Mu, R0, V0, Dt) -> propagate(Mu, R0, V0, Dt, #{}).
propagate(_Mu, R0, V0, Dt, _Opts) when Dt == 0 -> {ok, R0, V0, 0};
propagate(Mu, R0, V0, Dt, Opts) ->
    Tol = maps:get(tol, Opts, ?TOL),
    SqMu = math:sqrt(Mu),
    Rn = pq_vec3:norm(R0),
    Vr0 = pq_vec3:dot(R0, V0) / Rn,
    Alpha = 2.0 / Rn - pq_vec3:dot(V0, V0) / Mu,
    case kepler(SqMu * abs(Alpha) * Dt, Dt, Rn, Vr0, Alpha, SqMu, Tol, 0) of
        {ok, Chi, Iter} ->
            {S, C} = stumpff(Alpha * Chi * Chi),
            F = 1.0 - Chi * Chi / Rn * C,
            G = Dt - Chi * Chi * Chi / SqMu * S,
            R = pq_vec3:add(pq_vec3:scale(F, R0), pq_vec3:scale(G, V0)),
            Rm = pq_vec3:norm(R),
            Fdot = SqMu / (Rm * Rn) * (Alpha * Chi * Chi * Chi * S - Chi),
            Gdot = 1.0 - Chi * Chi / Rm * C,
            {ok, R, pq_vec3:add(pq_vec3:scale(Fdot, R0), pq_vec3:scale(Gdot, V0)), Iter};
        Err -> Err
    end.

kepler(_, _, _, _, _, _, _, ?MAX_ITER) -> {error, {no_convergence, ?MAX_ITER}};
kepler(Chi, Dt, R0, Vr0, Alpha, SqMu, Tol, Iter) ->
    {S, C} = stumpff(Alpha * Chi * Chi),
    F = R0 * Vr0 / SqMu * Chi * Chi * C + (1.0 - Alpha * R0) * Chi * Chi * Chi * S + R0 * Chi - SqMu * Dt,
    Fp = R0 * Vr0 / SqMu * Chi * (1.0 - Alpha * Chi * Chi * S) + (1.0 - Alpha * R0) * Chi * Chi * C + R0,
    Step = F / Fp,
    Chi1 = Chi - Step,
    case abs(Step) =< Tol * max(1.0, abs(Chi1)) of
        true -> {ok, Chi1, Iter + 1};
        false -> kepler(Chi1, Dt, R0, Vr0, Alpha, SqMu, Tol, Iter + 1)
    end.

%% the same at P bits: {ok, R, V, Iterations} with pq_mp components
propagate_mp(Mu0, R00, V00, Dt0, P) ->
    W = P + 64,
    F = fun(X) -> pq_mp:from(X, W) end,
    Add = fun(A, B) -> pq_mp:add(A, B, W) end, Sub = fun(A, B) -> pq_mp:sub(A, B, W) end,
    Mul = fun(A, B) -> pq_mp:mul(A, B, W) end, Div = fun(A, B) -> pq_mp:divide(A, B, W) end,
    Mu = F(Mu0), Dt = F(Dt0),
    R0 = list_to_tuple([F(X) || X <- tuple_to_list(R00)]), V0 = list_to_tuple([F(X) || X <- tuple_to_list(V00)]),
    SqMu = pq_mp:sqrt(Mu, W),
    Rn = pq_vec3:norm_mp(R0, W),
    Vr0 = Div(pq_vec3:dot_mp(R0, V0, W), Rn),
    Alpha = Sub(Div(F(2), Rn), Div(pq_vec3:dot_mp(V0, V0, W), Mu)),
    Chi0 = Mul(Mul(SqMu, pq_mp:from(abs(pq_mp:to_float(Alpha)), W)), Dt),
    % start from the float solution when there is one (fewer iterations), then Newton at W bits
    Chi1 = case kepler(pq_mp:to_float(Chi0), pq_mp:to_float(Dt), pq_mp:to_float(Rn), pq_mp:to_float(Vr0),
                       pq_mp:to_float(Alpha), pq_mp:to_float(SqMu), ?TOL, 0) of
               {ok, Cf, _} -> F(Cf);
               _ -> Chi0
           end,
    Newton = fun Newton(Chi, It) ->
                     Z = Mul(Alpha, Mul(Chi, Chi)),
                     {S, C} = stumpff_mp(Z, W),
                     Chi2 = Mul(Chi, Chi), Chi3 = Mul(Chi2, Chi),
                     Fv = Sub(Add(Add(Mul(Div(Mul(Rn, Vr0), SqMu), Mul(Chi2, C)), Mul(Sub(F(1), Mul(Alpha, Rn)), Mul(Chi3, S))), Mul(Rn, Chi)), Mul(SqMu, Dt)),
                     Fp = Add(Add(Mul(Div(Mul(Rn, Vr0), SqMu), Mul(Chi, Sub(F(1), Mul(Z, S)))), Mul(Sub(F(1), Mul(Alpha, Rn)), Mul(Chi2, C))), Rn),
                     Step = Div(Fv, Fp),
                     Next = Sub(Chi, Step),
                     case It >= ?MAX_ITER orelse pq_mp:to_float(Step) == 0.0 orelse
                          abs(pq_mp:to_float(Step)) < math:pow(2, -(P + 8)) * max(1.0, abs(pq_mp:to_float(Next))) of
                         true -> {Next, It + 1};
                         false -> Newton(Next, It + 1)
                     end
             end,
    {Chi, Iter} = Newton(Chi1, 0),
    Z = Mul(Alpha, Mul(Chi, Chi)),
    {S, C} = stumpff_mp(Z, W),
    Chi2 = Mul(Chi, Chi), Chi3 = Mul(Chi2, Chi),
    Fl = Sub(F(1), Div(Mul(Chi2, C), Rn)),
    G = Sub(Dt, Div(Mul(Chi3, S), SqMu)),
    R = pq_vec3:add_mp(pq_vec3:scale_mp(Fl, R0, W), pq_vec3:scale_mp(G, V0, W), W),
    Rm = pq_vec3:norm_mp(R, W),
    Fdot = Mul(Div(SqMu, Mul(Rm, Rn)), Sub(Mul(Alpha, Mul(Chi3, S)), Chi)),
    Gdot = Sub(F(1), Div(Mul(Chi2, C), Rm)),
    V = pq_vec3:add_mp(pq_vec3:scale_mp(Fdot, R0, W), pq_vec3:scale_mp(Gdot, V0, W), W),
    Out = fun(T) -> list_to_tuple([pq_mp:from(X, P) || X <- tuple_to_list(T)]) end,
    {ok, Out(R), Out(V), Iter}.

%% specific orbital energy v^2/2 - mu/r
energy(Mu, R, V) -> pq_vec3:dot(V, V) / 2 - Mu / pq_vec3:norm(R).

%% the period of a bound orbit of semi-major axis A
period(Mu, A) when A > 0 -> 2 * math:pi() * math:sqrt(A * A * A / Mu).

%% the mean motion sqrt(mu / a^3) of the orbit through {R, V}
mean_motion(Mu, {R, V}) ->
    A = -Mu / (2 * energy(Mu, R, V)),
    math:sqrt(Mu / (A * A * A)).

%% a circular orbit of radius A, inclination Inc, node Raan, argument of latitude U: {R, V}
circular(Mu, A, Inc, Raan, U) ->
    from_keplerian(Mu, #{a_m => A, e => 0.0, i_rad => Inc, raan_rad => Raan, argp_rad => 0.0, m_rad => U}).

%% the osculating classical elements of the orbit through {R, V}: {ok, #{a_m, e, i_rad, raan_rad, argp_rad, m_rad}}
%% (bound orbits; {error, not_bound} otherwise). For circular or equatorial orbits the node is measured from x and the
%% perigee taken at the node, so the position is still exact (the convention of swarm_orbit:keplerian/2).
keplerian(Mu, R, V) ->
    Rn = pq_vec3:norm(R), Vn2 = pq_vec3:dot(V, V),
    H = pq_vec3:cross(R, V), Hn = pq_vec3:norm(H),
    Energy = Vn2 / 2 - Mu / Rn,
    case Energy < 0 of
        false -> {error, not_bound};
        true ->
            A = -Mu / (2 * Energy),
            Ev = pq_vec3:scale(1 / Mu, pq_vec3:sub(pq_vec3:scale(Vn2 - Mu / Rn, R), pq_vec3:scale(pq_vec3:dot(R, V), V))),
            E = pq_vec3:norm(Ev),
            I = math:acos(pq_vec3:clamp(element(3, H) / Hn)),
            Nv = {-element(2, H), element(1, H), 0.0},
            Nn = pq_vec3:norm(Nv),
            Tiny = 1.0e-10,
            Raan = case Nn > Tiny of
                       true -> pq_vec3:mod2pi(math:atan2(element(2, Nv), element(1, Nv)));
                       false -> 0.0
                   end,
            Ref = case Nn > Tiny of true -> pq_vec3:scale(1 / Nn, Nv); false -> {1.0, 0.0, 0.0} end,
            Up = pq_vec3:unit(H),
            Arg = fun(X) -> pq_vec3:mod2pi(math:atan2(pq_vec3:dot(pq_vec3:cross(Ref, X), Up), pq_vec3:dot(Ref, X))) end,
            case E > 1.0e-9 of
                true ->
                    Argp = Arg(Ev),
                    Nu = pq_vec3:mod2pi(math:atan2(pq_vec3:dot(pq_vec3:cross(Ev, R), Up) / E, pq_vec3:dot(Ev, R) / E)),
                    Ea = 2 * math:atan(math:sqrt((1 - E) / (1 + E)) * math:tan(Nu / 2)),
                    M = pq_vec3:mod2pi(Ea - E * math:sin(Ea)),
                    {ok, #{a_m => A, e => E, i_rad => I, raan_rad => Raan, argp_rad => Argp, m_rad => M}};
                false ->
                    {ok, #{a_m => A, e => 0.0, i_rad => I, raan_rad => Raan, argp_rad => 0.0, m_rad => Arg(R)}}
            end
    end.

%% {R, V} from classical elements (the inverse of keplerian/3): Kepler's equation M = E - e sin E by Newton's method
from_keplerian(Mu, #{a_m := A, e := E, i_rad := I, raan_rad := O, argp_rad := W, m_rad := M}) ->
    Ea = solve_kepler(M, E),
    Nu = 2 * math:atan2(math:sqrt(1 + E) * math:sin(Ea / 2), math:sqrt(1 - E) * math:cos(Ea / 2)),
    P = A * (1 - E * E),
    Rn = P / (1 + E * math:cos(Nu)),
    % perifocal frame, then R3(-O) R1(-I) R3(-W)
    Rp = {Rn * math:cos(Nu), Rn * math:sin(Nu), 0.0},
    K = math:sqrt(Mu / P),
    Vp = {-K * math:sin(Nu), K * (E + math:cos(Nu)), 0.0},
    Q = pq_frames:mmul([pq_frames:r3(-O), pq_frames:r1(-I), pq_frames:r3(-W)]),
    {pq_frames:mvec(Q, Rp), pq_frames:mvec(Q, Vp)}.

solve_kepler(M, E) ->
    E0 = case E < 0.8 of true -> M; false -> math:pi() end,
    solve_kepler(M, E, E0, 0).
solve_kepler(_, _, X, ?MAX_ITER) -> X;
solve_kepler(M, E, X, N) ->
    D = (X - E * math:sin(X) - M) / (1 - E * math:cos(X)),
    case abs(D) < 1.0e-15 of
        true -> X - D;
        false -> solve_kepler(M, E, X - D, N + 1)
    end.

fact(0) -> 1;
fact(N) -> N * fact(N - 1).
