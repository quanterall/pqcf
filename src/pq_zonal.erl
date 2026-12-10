%% Zonal gravity terms of any degree about any axis (request from satellite-swarm-eagents, math inventory area 3b;
%% phase M1): the potential, its gradient, and the J2 secular rate of the argument of latitude. Float and pq_mp.
%%
%%   U_n = -mu J_n Re^n r^-(n+1) P_n(u),  u = (r . K) / r  (K the unit pole axis)
%%   a_n = grad U_n = -mu J_n Re^n r^-(n+2) ( -(n+1) P_n(u) r^ + P_n'(u) (K - u r^) )
%% the Legendre polynomials by (k+1) P_(k+1) = (2k+1) u P_k - k P_(k-1), their derivatives by
%% P'_(k+1) = P'_(k-1) + (2k+1) P_k (no division by 1 - u^2: exact at the poles).
%% Js: #{N => J_N}. The same formulas as swarm_perturb:zonal_accel/3 and zonal_potential/2, any degree.
%%
%% The fast path: prepare(Mu, Re, Js, K) once, then accel(Prepared, R). J2 alone has the closed form
%%   a = -(3/2) mu J2 Re^2 / r^5 ((1 - 5 s^2 / r^2) r + 2 s K),  s = K . r
%% (swarm_perturb's j2_accel about Z, here about any axis); other Js a flat recursion over the degrees.
-module(pq_zonal).
-export([legendre/2, accel/5, potential/5, accel_mp/6, u_rate/5, prepare/4, accel/2]).

%% {[P_0 .. P_N], [P'_0 .. P'_N]} at u
legendre(N, U) ->
    {Ps, _} = lists:foldl(fun(K, {Acc, _}) ->
                                  [Pk, Pk1 | _] = Acc,
                                  {[((2 * K + 1) * U * Pk - K * Pk1) / (K + 1) | Acc], ok}
                          end, {[U, 1.0], ok}, lists:seq(1, max(0, N - 1))),
    P = lists:sublist(lists:reverse(Ps), N + 1),
    D = derivs(P),
    {P, D}.

derivs(P) ->
    N = length(P) - 1,
    Pt = list_to_tuple(P),
    {Ds, _} = lists:foldl(fun(K, {Acc, _}) ->
                                  % P'_(k+1) = P'_(k-1) + (2k+1) P_k
                                  [_Dk, Dk1 | _] = Acc,
                                  {[Dk1 + (2 * K + 1) * element(K + 1, Pt) | Acc], ok}
                          end, {[1.0, 0.0], ok}, lists:seq(1, max(0, N - 1))),
    lists:sublist(lists:reverse(Ds), N + 1).

%% the acceleration of the zonal terms Js about the unit axis K at R
accel(Mu, Re, Js, K, R) ->
    Rn = pq_vec3:norm(R),
    Rh = pq_vec3:scale(1 / Rn, R),
    U = pq_vec3:dot(Rh, K),
    Nmax = lists:max([0 | maps:keys(Js)]),
    {P, D} = legendre(Nmax, U),
    maps:fold(fun(N, Jn, Acc) ->
                      C = -Mu * Jn * math:pow(Re, N) / math:pow(Rn, N + 2),
                      Term = pq_vec3:add(pq_vec3:scale(-(N + 1) * lists:nth(N + 1, P), Rh),
                                         pq_vec3:scale(lists:nth(N + 1, D), pq_vec3:sub(K, pq_vec3:scale(U, Rh)))),
                      pq_vec3:add(Acc, pq_vec3:scale(C, Term))
              end, {0.0, 0.0, 0.0}, Js).

%% a prepared model for accel/2
prepare(Mu, Re, Js, {Kx, Ky, Kz}) ->
    case maps:to_list(maps:filter(fun(_, J) -> J /= 0 end, Js)) of
        [{2, J2}] -> {zonal_j2, float(1.5 * Mu * J2 * Re * Re), float(Kx), float(Ky), float(Kz)};
        _ ->
            Nmax = lists:max([1 | maps:keys(Js)]),
            Jt = list_to_tuple([float(maps:get(N, Js, 0.0)) || N <- lists:seq(1, Nmax)]),
            {zonal, float(Mu), float(Re), Nmax, Jt, float(Kx), float(Ky), float(Kz)}
    end.

%% the acceleration at R = {X, Y, Z} for a prepared model
accel({zonal_j2, K, Kx, Ky, Kz}, {X, Y, Z}) when is_float(K), is_float(Kx), is_float(Ky), is_float(Kz),
                                                  is_float(X), is_float(Y), is_float(Z) ->
    R2 = X * X + Y * Y + Z * Z,
    R = math:sqrt(R2),
    S = Kx * X + Ky * Y + Kz * Z,
    F = K / (R2 * R2 * R),
    G = F * (5.0 * S * S / R2 - 1.0),
    H = -2.0 * F * S,
    {G * X + H * Kx, G * Y + H * Ky, G * Z + H * Kz};
accel({zonal_j2, _, _, _, _} = P, {X, Y, Z}) -> accel(P, {float(X), float(Y), float(Z)});
accel({zonal, Mu, Re, Nmax, Jt, Kx, Ky, Kz}, {X, Y, Z}) ->
    R2 = X * X + Y * Y + Z * Z,
    R = math:sqrt(R2),
    U = (Kx * X + Ky * Y + Kz * Z) / R,
    % S1 = sum J_n Re^n r^-(n+2) (n+1) P_n, S2 = sum J_n Re^n r^-(n+2) P_n' (n >= 1: P_1 = u, P_1' = 1)
    Q1 = Re / (R2 * R),
    {S1, S2} = zonal_sums(2, Nmax, Jt, U, Re / R, Q1, U, 1.0, 1.0, 0.0, element(1, Jt) * Q1 * 2.0 * U, element(1, Jt) * Q1),
    % a = -mu sum J_n q_n (-(n+1) P_n r^ + P_n' (K - u r^)), r^ = R / r
    A = Mu * (S1 + S2 * U) / R,
    B = -Mu * S2,
    {A * X + B * Kx, A * Y + B * Ky, A * Z + B * Kz}.

%% degree N from N-1 (P, P' of N-1 and N-2; Q the factor Re^(N-1) r^-(N+1))
zonal_sums(N, Nmax, _, _, _, _, _, _, _, _, S1, S2) when N > Nmax -> {S1, S2};
zonal_sums(N, Nmax, Jt, U, Rr, Q1, P1, P0, D1, D0, S1, S2) ->
    P = ((2 * N - 1) * U * P1 - (N - 1) * P0) / N,
    D = D0 + (2 * N - 1) * P1,
    Q = Q1 * Rr,
    J = element(N, Jt),
    zonal_sums(N + 1, Nmax, Jt, U, Rr, Q, P, P1, D, D1, S1 + J * Q * (N + 1) * P, S2 + J * Q * D).

%% the zonal potential sum U_n at R (a = grad U; the energy is v^2/2 - mu/r - U)
potential(Mu, Re, Js, K, R) ->
    Rn = pq_vec3:norm(R),
    U = pq_vec3:dot(R, K) / Rn,
    Nmax = lists:max([0 | maps:keys(Js)]),
    {P, _} = legendre(Nmax, U),
    -Mu / Rn * lists:sum([Jn * math:pow(Re / Rn, N) * lists:nth(N + 1, P) || {N, Jn} <- maps:to_list(Js)]).

%% the acceleration at P bits (inputs numbers or pq_mp; Js values numbers, rationals {A, B} or pq_mp)
accel_mp(Mu0, Re0, Js, K0, R0, P) ->
    W = P + 32,
    F = fun(X) -> pq_mp:from(X, W) end,
    Add = fun(A, B) -> pq_mp:add(A, B, W) end, Sub = fun(A, B) -> pq_mp:sub(A, B, W) end,
    Mul = fun(A, B) -> pq_mp:mul(A, B, W) end, Div = fun(A, B) -> pq_mp:divide(A, B, W) end,
    Mu = F(Mu0), Re = F(Re0),
    R = list_to_tuple([F(X) || X <- tuple_to_list(R0)]), K = list_to_tuple([F(X) || X <- tuple_to_list(K0)]),
    Rn = pq_vec3:norm_mp(R, W),
    Rh = pq_vec3:scale_mp(Div(F(1), Rn), R, W),
    U = pq_vec3:dot_mp(Rh, K, W),
    Nmax = lists:max([0 | maps:keys(Js)]),
    Ps = lists:foldl(fun(Kk, Acc) ->
                             [Pk, Pk1 | _] = Acc,
                             [Div(Sub(Mul(Mul(F(2 * Kk + 1), U), Pk), Mul(F(Kk), Pk1)), F(Kk + 1)) | Acc]
                     end, [U, F(1)], lists:seq(1, max(0, Nmax - 1))),
    Pl = lists:sublist(lists:reverse(Ps), Nmax + 1),
    Pt = list_to_tuple(Pl),
    Ds = lists:foldl(fun(Kk, Acc) -> [_, Dk1 | _] = Acc, [Add(Dk1, Mul(F(2 * Kk + 1), element(Kk + 1, Pt))) | Acc] end,
                     [F(1), F(0)], lists:seq(1, max(0, Nmax - 1))),
    Dl = lists:sublist(lists:reverse(Ds), Nmax + 1),
    Pow = fun Pow(_, 0) -> F(1); Pow(X, E) -> Mul(X, Pow(X, E - 1)) end,
    Sum = maps:fold(fun(N, Jn, Acc) ->
                            C = pq_mp:neg(Div(Mul(Mul(Mu, F(Jn)), Pow(Re, N)), Pow(Rn, N + 2))),
                            Term = pq_vec3:add_mp(pq_vec3:scale_mp(Mul(F(-(N + 1)), lists:nth(N + 1, Pl)), Rh, W),
                                                  pq_vec3:scale_mp(lists:nth(N + 1, Dl), pq_vec3:sub_mp(K, pq_vec3:scale_mp(U, Rh, W), W), W), W),
                            pq_vec3:add_mp(Acc, pq_vec3:scale_mp(C, Term, W), W)
                    end, {F(0), F(0), F(0)}, Js),
    list_to_tuple([pq_mp:from(X, P) || X <- tuple_to_list(Sum)]).

%% the secular rate of the argument of latitude under J2 (rad/s): n + (3/4) n J2 (Re/p)^2 [(5 cos^2 i - 1) +
%% sqrt(1 - e^2)(3 cos^2 i - 1)] (D. A. Vallado, Fundamentals of Astrodynamics and Applications, 9.6: the rates of the
%% argument of perigee and of the mean anomaly); J2 = 0 gives the mean motion (swarm_perturb:u_rate/2)
u_rate(Mu, Re, J2, R, V) ->
    H = pq_vec3:cross(R, V),
    A = -Mu / (2 * pq_kepler:energy(Mu, R, V)),
    N = math:sqrt(Mu / (A * A * A)),
    Hn = pq_vec3:norm(H),
    P = Hn * Hn / Mu,
    CosI = element(3, H) / Hn,
    Ecc2 = max(0.0, 1 - P / A),
    K = N * J2 * (Re / P) * (Re / P),
    N + 0.75 * K * ((5 * CosI * CosI - 1) + math:sqrt(1 - Ecc2) * (3 * CosI * CosI - 1)).
