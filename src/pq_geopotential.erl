%% The Earth's gravity field as spherical harmonics (request from satellite-swarm-eagents, 9 Dec 2026; phase G1):
%% fully normalised associated Legendre functions, the potential and its Cartesian gradient by Cunningham's V/W
%% recursions, and the normalisation factors; a float path for speed and an exact / arbitrary-precision path for
%% references and Lean certificates, from the same recursions.
%%
%% Conventions (O. Montenbruck, E. Gill, Satellite Orbits, Springer 2000, section 3.2; W. A. Heiskanen, H. Moritz,
%% Physical Geodesy, 1967): no Condon-Shortley phase; P_nm(t) = (1 - t^2)^(m/2) d^m P_n / dt^m, t = sin(latitude);
%% fully normalised P̄_nm = N_nm P_nm, C̄_nm = C_nm / N_nm, S̄_nm = S_nm / N_nm, with
%%   N_nm = sqrt((2 - delta_0m)(2n + 1)(n - m)! / (n + m)!)           (normalisation/2 gives N_nm^2 exactly);
%%   U(r) = (GM/R) sum_n sum_m (C_nm V_nm + S_nm W_nm), V_nm + i W_nm = (R/r)^(n+1) P_nm(sin phi) e^(i m lambda).
%% Cunningham's recursions (Montenbruck and Gill, eqs. 3.29-3.31), with r^2 = x^2 + y^2 + z^2:
%%   V_00 = R/r, W_00 = 0;
%%   V_mm = (2m-1) [ (x R/r^2) V_(m-1,m-1) - (y R/r^2) W_(m-1,m-1) ],  W_mm = (2m-1) [ (x R/r^2) W_.. + (y R/r^2) V_.. ];
%%   V_nm = ((2n-1)/(n-m)) (z R/r^2) V_(n-1,m) - ((n+m-1)/(n-m)) (R^2/r^2) V_(n-2,m), the same for W;
%% and the acceleration (eq. 3.33), times GM/R^2:
%%   m = 0:  x'' = -C_n0 V_(n+1,1),  y'' = -C_n0 W_(n+1,1)
%%   m > 0:  x'' = 1/2 [ -C V_(n+1,m+1) - S W_(n+1,m+1) + (n-m+2)!/(n-m)! (C V_(n+1,m-1) + S W_(n+1,m-1)) ]
%%           y'' = 1/2 [ -C W_(n+1,m+1) + S V_(n+1,m+1) + (n-m+2)!/(n-m)! (-C W_(n+1,m-1) + S V_(n+1,m-1)) ]
%%   z'' = (n-m+1) [ -C V_(n+1,m) - S W_(n+1,m) ]
%% (C, S unnormalised here; the functions below take normalised coefficients and convert.)
%%
%% The polynomial form (for exact work and certificates): V_nm = R^(n+1) h_nm / r^(2n+1), W_nm = R^(n+1) g_nm / r^(2n+1),
%% h_nm and g_nm homogeneous polynomials of degree n in x, y, z with rational coefficients (harmonic_polys/1).
%%
%% A model: #{gm => GM, r => R, n => N, c => #{{N, M} => C̄}, s => #{{N, M} => S̄}} (normalised; missing terms 0).
-module(pq_geopotential).
-export([normalisation/2, legendre/3, legendre_derivative/4, field/3, potential/3, harmonic_polys/1,
         unnormalised_coefficients/1, prepare/2, accel/2, accel_many/2, accel_mp/4,
         jet_system/3, jacobi/3, jacobi_mp/4]).

%%% Normalisation factors, exactly

%% N_nm^2 = (2 - delta_0m)(2n + 1)(n - m)! / (n + m)!, as a rational {P, Q}
normalisation(N, M) when M >= 0, M =< N ->
    qn({(case M of 0 -> 1; _ -> 2 end) * (2 * N + 1) * fact(N - M), fact(N + M)}).

%%% Fully normalised Legendre functions (floats), by the standard stable recurrences

%% P̄_nm(sin phi) for n =< Nmax, T = sin phi, U = cos phi: a map #{{N, M} => float}
legendre(Nmax, T, U) ->
    P0 = #{{0, 0} => 1.0},
    % sectorials: P̄_11 = sqrt 3 U, P̄_mm = sqrt((2m+1)/(2m)) U P̄_(m-1,m-1)
    P1 = lists:foldl(fun(M, Acc) ->
                             F = case M of 1 -> math:sqrt(3.0); _ -> math:sqrt((2 * M + 1) / (2 * M)) end,
                             Acc#{{M, M} => F * U * maps:get({M - 1, M - 1}, Acc)}
                     end, P0, lists:seq(1, Nmax)),
    % P̄_(m+1,m) = sqrt(2m+3) T P̄_mm; then P̄_nm = a T P̄_(n-1,m) - b P̄_(n-2,m)
    lists:foldl(fun(M, Acc) ->
                        Acc1 = case M + 1 =< Nmax of
                                   true -> Acc#{{M + 1, M} => math:sqrt(2 * M + 3) * T * maps:get({M, M}, Acc)};
                                   false -> Acc
                               end,
                        lists:foldl(fun(N, A) ->
                                            Aa = math:sqrt((2 * N - 1) * (2 * N + 1) / ((N - M) * (N + M))),
                                            Bb = math:sqrt((2 * N + 1) * (N + M - 1) * (N - M - 1) / ((N - M) * (N + M) * (2 * N - 3))),
                                            A#{{N, M} => Aa * T * maps:get({N - 1, M}, A) - Bb * maps:get({N - 2, M}, A)}
                                    end, Acc1, seq(M + 2, Nmax))
                end, P1, lists:seq(0, Nmax)).

seq(A, B) when A > B -> [];
seq(A, B) -> lists:seq(A, B).

%% dP̄_nm / dphi = sqrt((n-m)(n+m+1) / k) P̄_(n,m+1) - m tan(phi) P̄_nm, k = 2 for m = 0 else 1 (the factor from the
%% normalisation's (2 - delta_0m)); P̄_(n,n+1) = 0
legendre_derivative(Nmax, T, U, P) ->
    _ = Nmax,
    maps:map(fun({N, M}, Pnm) ->
                     K = case M of 0 -> 2; _ -> 1 end,
                     Up = case M + 1 =< N of true -> maps:get({N, M + 1}, P); false -> 0.0 end,
                     math:sqrt((N - M) * (N + M + 1) / K) * Up - M * (T / U) * Pnm
             end, P).

%%% The field (floats): Cunningham's V/W, normalised coefficients converted to unnormalised ones

%% the acceleration {Ax, Ay, Az} at {X, Y, Z} (the model's frame, metres), Opts #{central => false} drops n = 0
field(Model, {X, Y, Z}, Opts) ->
    #{gm := GM, r := R, n := Nmax} = Model,
    {C, S} = unnormalised_coefficients(Model),
    {V, W} = vw(R, X, Y, Z, Nmax + 1),
    Min = case maps:get(central, Opts, true) of true -> 0; false -> 2 end,
    {Ax, Ay, Az} =
        lists:foldl(fun({N, M}, {Sx, Sy, Sz}) ->
                            Cnm = maps:get({N, M}, C, 0.0), Snm = maps:get({N, M}, S, 0.0),
                            Vg = fun(I, J) -> maps:get({I, J}, V) end, Wg = fun(I, J) -> maps:get({I, J}, W) end,
                            case M of
                                0 ->
                                    {Sx - Cnm * Vg(N + 1, 1), Sy - Cnm * Wg(N + 1, 1), Sz + (N + 1) * (-Cnm * Vg(N + 1, 0))};
                                _ ->
                                    F = fact(N - M + 2) / fact(N - M),
                                    Dx = 0.5 * ((-Cnm * Vg(N + 1, M + 1) - Snm * Wg(N + 1, M + 1)) + F * (Cnm * Vg(N + 1, M - 1) + Snm * Wg(N + 1, M - 1))),
                                    Dy = 0.5 * ((-Cnm * Wg(N + 1, M + 1) + Snm * Vg(N + 1, M + 1)) + F * (-Cnm * Wg(N + 1, M - 1) + Snm * Vg(N + 1, M - 1))),
                                    Dz = (N - M + 1) * (-Cnm * Vg(N + 1, M) - Snm * Wg(N + 1, M)),
                                    {Sx + Dx, Sy + Dy, Sz + Dz}
                            end
                    end, {0.0, 0.0, 0.0}, [{N, M} || N <- lists:seq(Min, Nmax), M <- lists:seq(0, N), N =/= 1]),
    K = GM / (R * R),
    {K * Ax, K * Ay, K * Az}.

%% the potential U at {X, Y, Z}
potential(Model, {X, Y, Z}, Opts) ->
    #{gm := GM, r := R, n := Nmax} = Model,
    {C, S} = unnormalised_coefficients(Model),
    {V, W} = vw(R, X, Y, Z, Nmax),
    Min = case maps:get(central, Opts, true) of true -> 0; false -> 2 end,
    Sum = lists:sum([maps:get({N, M}, C, 0.0) * maps:get({N, M}, V) + maps:get({N, M}, S, 0.0) * maps:get({N, M}, W)
                     || N <- lists:seq(Min, Nmax), M <- lists:seq(0, N), N =/= 1]),
    GM / R * Sum.

%% the model's coefficients unnormalised (C_nm = N_nm C̄_nm), as floats; C̄_00 = 1 when absent
unnormalised_coefficients(#{n := Nmax} = Model) ->
    Cb = maps:merge(#{{0, 0} => 1.0}, maps:get(c, Model, #{})),
    Sb = maps:get(s, Model, #{}),
    Nf = fun(N, M) -> {P, Q} = normalisation(N, M), math:sqrt(P / Q) end,
    Keys = [{N, M} || N <- lists:seq(0, Nmax), M <- lists:seq(0, N)],
    {maps:from_list([{K, Nf(N, M) * maps:get(K, Cb, 0.0)} || {N, M} = K <- Keys]),
     maps:from_list([{K, Nf(N, M) * maps:get(K, Sb, 0.0)} || {N, M} = K <- Keys])}.

%% V_nm, W_nm for n =< Nmax (floats)
vw(R, X, Y, Z, Nmax) ->
    R2 = X * X + Y * Y + Z * Z,
    Rho = R * R / R2,
    X0 = X * R / R2, Y0 = Y * R / R2, Z0 = Z * R / R2,
    V0 = #{{0, 0} => R / math:sqrt(R2)}, W0 = #{{0, 0} => 0.0},
    lists:foldl(fun(M, {V, W}) ->
                        {V1, W1} = case M of
                                       0 -> {V, W};
                                       _ ->
                                           Vp = maps:get({M - 1, M - 1}, V), Wp = maps:get({M - 1, M - 1}, W),
                                           {V#{{M, M} => (2 * M - 1) * (X0 * Vp - Y0 * Wp)},
                                            W#{{M, M} => (2 * M - 1) * (X0 * Wp + Y0 * Vp)}}
                                   end,
                        lists:foldl(fun(N, {Va, Wa}) ->
                                            A = (2 * N - 1) / (N - M), B = (N + M - 1) / (N - M),
                                            G = fun(Mp) -> maps:get({N - 2, M}, Mp, 0.0) end,
                                            {Va#{{N, M} => A * Z0 * maps:get({N - 1, M}, Va) - B * Rho * G(Va)},
                                             Wa#{{N, M} => A * Z0 * maps:get({N - 1, M}, Wa) - B * Rho * G(Wa)}}
                                    end, {V1, W1}, lists:seq(M + 1, Nmax))
                end, {V0, W0}, lists:seq(0, Nmax)).

%%% The fast path: a prepared model (coefficients unnormalised once), V and W as tuples of columns

%% Opts: central => false drops n = 0. The result is for accel/2 and accel_many/2. Degrees 2 .. 10 use the
%% straight-line code of pq_geopotential_unrolled (generated by tools/gen_geopotential_unrolled.erl: about 1.3 us a call
%% at degree 8, five times the general path); other degrees, or Opts unrolled => false, the general path below.
prepare(#{n := Nmax} = Model, Opts) when Nmax >= 2 ->
    case Nmax =< pq_geopotential_unrolled:max_degree() andalso maps:get(unrolled, Opts, true) of
        true -> prepare_unrolled(Model, Opts);
        false -> prepare_general(Model, Opts)
    end;
prepare(Model, Opts) -> prepare_general(Model, Opts).

prepare_unrolled(#{gm := GM, r := R, n := Nmax} = Model, Opts) ->
    {C, S} = unnormalised_coefficients(Model),
    C00 = case maps:get(central, Opts, true) of true -> float(maps:get({0, 0}, C, 1.0)); false -> 0.0 end,
    Slots = [{N, M} || N <- lists:seq(2, Nmax), M <- lists:seq(0, N)],
    Cs = list_to_tuple([C00 | [float(maps:get(K, C, 0.0)) || K <- Slots]]),
    Ss = list_to_tuple([0.0 | [float(maps:get(K, S, 0.0)) || K <- Slots]]),
    {geo_unrolled, float(GM / (R * R)), float(R), Nmax, Cs, Ss}.

prepare_general(Model, Opts) ->
    #{gm := GM, r := R, n := Nmax} = Model,
    {C, S} = unnormalised_coefficients(Model),
    Min = case maps:get(central, Opts, true) of true -> 0; false -> 2 end,
    Terms = [{N, M, maps:get({N, M}, C, 0.0), maps:get({N, M}, S, 0.0), fact(N - M + 2) / fact(N - M)}
             || N <- lists:seq(Min, Nmax), M <- lists:seq(0, N), N =/= 1,
                not (maps:get({N, M}, C, 0.0) == 0 andalso maps:get({N, M}, S, 0.0) == 0)],
    {geo, GM / (R * R), R, Nmax, Terms}.

%% the accelerations at a list of positions (one call for many satellites)
accel_many(Prepared, Positions) -> [accel(Prepared, P) || P <- Positions].

%% the acceleration at {X, Y, Z} for a prepared model
accel({geo_unrolled, K, R, N, Cs, Ss}, {X, Y, Z}) ->
    pq_geopotential_unrolled:accel(N, K, R, Cs, Ss, X, Y, Z);
accel({geo, K, R, Nmax, Terms}, {X, Y, Z}) ->
    {V, W} = vw_columns(R, X, Y, Z, Nmax + 1),
    % column M holds n = M .. Nmax+1: V_nm = element(n - m + 1, element(m + 1, V))
    G = fun(T, N, M) -> element(N - M + 1, element(M + 1, T)) end,
    {Ax, Ay, Az} = accel_terms(Terms, V, W, G, 0.0, 0.0, 0.0),
    {K * Ax, K * Ay, K * Az}.

accel_terms([], _, _, _, Ax, Ay, Az) -> {Ax, Ay, Az};
accel_terms([{N, 0, C, _, _} | Rest], V, W, G, Ax, Ay, Az) ->
    accel_terms(Rest, V, W, G, Ax - C * G(V, N + 1, 1), Ay - C * G(W, N + 1, 1), Az - (N + 1) * C * G(V, N + 1, 0));
accel_terms([{N, M, C, S, F} | Rest], V, W, G, Ax, Ay, Az) ->
    Vp = G(V, N + 1, M + 1), Wp = G(W, N + 1, M + 1), Vm = G(V, N + 1, M - 1), Wm = G(W, N + 1, M - 1),
    Dx = 0.5 * ((-C * Vp - S * Wp) + F * (C * Vm + S * Wm)),
    Dy = 0.5 * ((-C * Wp + S * Vp) + F * (-C * Wm + S * Vm)),
    Dz = (N - M + 1) * (-C * G(V, N + 1, M) - S * G(W, N + 1, M)),
    accel_terms(Rest, V, W, G, Ax + Dx, Ay + Dy, Az + Dz).

vw_columns(R, X, Y, Z, Nmax) ->
    R2 = X * X + Y * Y + Z * Z,
    Rho = R * R / R2,
    X0 = X * R / R2, Y0 = Y * R / R2, Z0 = Z * R / R2,
    {Vs, Ws, _} = lists:foldl(fun(M, {Va, Wa, {Vd, Wd}}) ->
                                      {Vmm, Wmm} = case M of
                                                       0 -> {Vd, Wd};
                                                       _ -> {(2 * M - 1) * (X0 * Vd - Y0 * Wd), (2 * M - 1) * (X0 * Wd + Y0 * Vd)}
                                                   end,
                                      {Vc, Wc} = column(M, Nmax, Z0, Rho, Vmm, Wmm),
                                      {[Vc | Va], [Wc | Wa], {Vmm, Wmm}}
                              end, {[], [], {R / math:sqrt(R2), 0.0}}, lists:seq(0, Nmax)),
    {list_to_tuple(lists:reverse(Vs)), list_to_tuple(lists:reverse(Ws))}.

%% the column n = M .. Nmax for one order M, from the sectorial value
column(M, Nmax, Z0, Rho, Vmm, Wmm) ->
    column(M + 1, M, Nmax, Z0, Rho, Vmm, Wmm, 0.0, 0.0, [Vmm], [Wmm]).
column(N, _, Nmax, _, _, _, _, _, _, Vacc, Wacc) when N > Nmax ->
    {list_to_tuple(lists:reverse(Vacc)), list_to_tuple(lists:reverse(Wacc))};
column(N, M, Nmax, Z0, Rho, V1, W1, V2, W2, Vacc, Wacc) ->
    A = (2 * N - 1) / (N - M), B = (N + M - 1) / (N - M),
    V = A * Z0 * V1 - B * Rho * V2, W = A * Z0 * W1 - B * Rho * W2,
    column(N + 1, M, Nmax, Z0, Rho, V, W, V1, W1, [V | Vacc], [W | Wacc]).

%%% The arbitrary-precision path (pq_mp), for references: the same recursions, every number to P bits. Model
%%% values may be integers, rationals {P, Q} or floats (taken exactly); returns {Ax, Ay, Az} as pq_mp numbers.

accel_mp(Model, {X0, Y0, Z0}, Opts, P) ->
    #{gm := GM0, r := R0, n := Nmax} = Model,
    W = P + 32,
    F = fun(V) -> pq_mp:from(V, W) end,
    Add = fun(A, B) -> pq_mp:add(A, B, W) end, Sub = fun(A, B) -> pq_mp:sub(A, B, W) end,
    Mul = fun(A, B) -> pq_mp:mul(A, B, W) end, Div = fun(A, B) -> pq_mp:divide(A, B, W) end,
    X = F(X0), Y = F(Y0), Z = F(Z0), R = F(R0), GM = F(GM0),
    R2 = Add(Add(Mul(X, X), Mul(Y, Y)), Mul(Z, Z)),
    Rho = Div(Mul(R, R), R2),
    Xr = Div(Mul(X, R), R2), Yr = Div(Mul(Y, R), R2), Zr = Div(Mul(Z, R), R2),
    Top = Nmax + 1,
    {V, Wm} = lists:foldl(
                fun(M, {Va, Wa}) ->
                        {Vmm, Wmm} = case M of
                                         0 -> {Div(R, pq_mp:sqrt(R2, W)), F(0)};
                                         _ ->
                                             Vp = maps:get({M - 1, M - 1}, Va), Wp = maps:get({M - 1, M - 1}, Wa),
                                             K = F(2 * M - 1),
                                             {Mul(K, Sub(Mul(Xr, Vp), Mul(Yr, Wp))), Mul(K, Add(Mul(Xr, Wp), Mul(Yr, Vp)))}
                                     end,
                        lists:foldl(fun(N, {Vb, Wb}) ->
                                            A = F({2 * N - 1, N - M}), B = F({N + M - 1, N - M}),
                                            G = fun(Mp) -> maps:get({N - 2, M}, Mp, F(0)) end,
                                            {Vb#{{N, M} => Sub(Mul(Mul(A, Zr), maps:get({N - 1, M}, Vb)), Mul(Mul(B, Rho), G(Vb)))},
                                             Wb#{{N, M} => Sub(Mul(Mul(A, Zr), maps:get({N - 1, M}, Wb)), Mul(Mul(B, Rho), G(Wb)))}}
                                    end, {Va#{{M, M} => Vmm}, Wa#{{M, M} => Wmm}}, seq(M + 1, Top))
                end, {#{}, #{}}, lists:seq(0, Top)),
    Cb = maps:merge(#{{0, 0} => 1}, maps:get(c, Model, #{})), Sb = maps:get(s, Model, #{}),
    Nf = fun(N, M) -> {Pn, Qn} = normalisation(N, M), pq_mp:sqrt(F({Pn, Qn}), W) end,
    Min = case maps:get(central, Opts, true) of true -> 0; false -> 2 end,
    Vg = fun(I, J) -> maps:get({I, J}, V) end, Wg = fun(I, J) -> maps:get({I, J}, Wm) end,
    {Ax, Ay, Az} =
        lists:foldl(fun({N, M}, {Sx, Sy, Sz}) ->
                            C = Mul(Nf(N, M), F(maps:get({N, M}, Cb, 0))), S = Mul(Nf(N, M), F(maps:get({N, M}, Sb, 0))),
                            case M of
                                0 -> {Sub(Sx, Mul(C, Vg(N + 1, 1))), Sub(Sy, Mul(C, Wg(N + 1, 1))), Sub(Sz, Mul(F(N + 1), Mul(C, Vg(N + 1, 0))))};
                                _ ->
                                    Fc = F(fact(N - M + 2) div fact(N - M)), H = F({1, 2}),
                                    Dx = Mul(H, Add(Sub(pq_mp:neg(Mul(C, Vg(N + 1, M + 1))), Mul(S, Wg(N + 1, M + 1))),
                                                    Mul(Fc, Add(Mul(C, Vg(N + 1, M - 1)), Mul(S, Wg(N + 1, M - 1)))))),
                                    Dy = Mul(H, Add(Add(pq_mp:neg(Mul(C, Wg(N + 1, M + 1))), Mul(S, Vg(N + 1, M + 1))),
                                                    Mul(Fc, Add(pq_mp:neg(Mul(C, Wg(N + 1, M - 1))), Mul(S, Vg(N + 1, M - 1)))))),
                                    Dz = Mul(F(N - M + 1), pq_mp:neg(Add(Mul(C, Vg(N + 1, M)), Mul(S, Wg(N + 1, M))))),
                                    {Add(Sx, Dx), Add(Sy, Dy), Add(Sz, Dz)}
                            end
                    end, {F(0), F(0), F(0)}, [{N, M} || N <- lists:seq(Min, Nmax), M <- lists:seq(0, N), N =/= 1]),
    K = Div(GM, Mul(R, R)),
    {pq_mp:from(Mul(K, Ax), P), pq_mp:from(Mul(K, Ay), P), pq_mp:from(Mul(K, Az), P)}.

%%% For the Taylor integrator (phase G2): the motion in the Earth-fixed frame turning at Omega about z, as pq_jet
%%% expressions with the V/W recursion as a straight-line program (pq_jet's lets), and the Jacobi integral

%% {Lets, Rhs, States}: the state [x, y, z, vx, vy, vz] (Earth-fixed), Rhs its derivatives:
%%   x' = vx, ..;  vx' = ax + 2 Omega vy + Omega^2 x,  vy' = ay - 2 Omega vx + Omega^2 y,  vz' = az
%% (a = the field's acceleration; -2 Omega x v the Coriolis and -Omega x (Omega x r) the centrifugal term).
%% For pq_jet:integrate(Rhs, t, States, T0, Y0, T1, #{lets => Lets}). Opts as field/3 (central => false drops n = 0).
jet_system(Model, Omega, Opts) ->
    #{gm := GM, r := R, n := Nmax} = Model,
    {C, S} = unnormalised_coefficients(Model),
    Sym = fun(A) -> {sym, A} end,
    X = Sym(x), Y = Sym(y), Z = Sym(z),
    V = fun(N, M) -> Sym(list_to_atom("v_" ++ integer_to_list(N) ++ "_" ++ integer_to_list(M))) end,
    W = fun(N, M) -> Sym(list_to_atom("w_" ++ integer_to_list(N) ++ "_" ++ integer_to_list(M))) end,
    Name = fun({sym, A}) -> A end,
    Top = Nmax + 1,
    Base = [{rr, {add, [{pow, X, 2}, {pow, Y, 2}, {pow, Z, 2}]}},
            {inv, {pow, Sym(rr), -1}},
            {x0, {mul, [R, X, Sym(inv)]}}, {y0, {mul, [R, Y, Sym(inv)]}}, {z0, {mul, [R, Z, Sym(inv)]}},
            {rho, {mul, [R * R, Sym(inv)]}},
            {Name(V(0, 0)), {mul, [R, {pow, Sym(rr), {rat, -1, 2}}]}},
            {Name(W(0, 0)), 0}],
    Rec = lists:append(
            [case M > 0 of
                 true -> [{Name(V(M, M)), {mul, [2 * M - 1, {add, [{mul, [Sym(x0), V(M - 1, M - 1)]}, {mul, [-1, Sym(y0), W(M - 1, M - 1)]}]}]}},
                          {Name(W(M, M)), {mul, [2 * M - 1, {add, [{mul, [Sym(x0), W(M - 1, M - 1)]}, {mul, [Sym(y0), V(M - 1, M - 1)]}]}]}}];
                 false -> []
             end ++
             lists:append([[{Name(V(N, M)), {add, [{mul, [{rat, 2 * N - 1, N - M}, Sym(z0), V(N - 1, M)]} |
                                                   [{mul, [{rat, -(N + M - 1), N - M}, Sym(rho), V(N - 2, M)]} || N - 2 >= M]]}},
                            {Name(W(N, M)), {add, [{mul, [{rat, 2 * N - 1, N - M}, Sym(z0), W(N - 1, M)]} |
                                                   [{mul, [{rat, -(N + M - 1), N - M}, Sym(rho), W(N - 2, M)]} || N - 2 >= M]]}}]
                           || N <- seq(M + 1, Top)])
             || M <- lists:seq(0, Top)]),
    Min = case maps:get(central, Opts, true) of true -> 0; false -> 2 end,
    K = GM / (R * R),
    Terms = [{N, M, maps:get({N, M}, C, 0.0), maps:get({N, M}, S, 0.0)}
             || N <- lists:seq(Min, Nmax), M <- lists:seq(0, N), N =/= 1,
                not (maps:get({N, M}, C, 0.0) == 0 andalso maps:get({N, M}, S, 0.0) == 0)],
    Comp = fun(Cn, Sn, N, M) ->
                   case M of
                       0 -> {{mul, [-Cn, V(N + 1, 1)]}, {mul, [-Cn, W(N + 1, 1)]}, {mul, [-(N + 1) * Cn, V(N + 1, 0)]}};
                       _ ->
                           F = fact(N - M + 2) / fact(N - M),
                           {{add, [{mul, [-0.5 * Cn, V(N + 1, M + 1)]}, {mul, [-0.5 * Sn, W(N + 1, M + 1)]},
                                   {mul, [0.5 * F * Cn, V(N + 1, M - 1)]}, {mul, [0.5 * F * Sn, W(N + 1, M - 1)]}]},
                            {add, [{mul, [-0.5 * Cn, W(N + 1, M + 1)]}, {mul, [0.5 * Sn, V(N + 1, M + 1)]},
                                   {mul, [-0.5 * F * Cn, W(N + 1, M - 1)]}, {mul, [0.5 * F * Sn, V(N + 1, M - 1)]}]},
                            {add, [{mul, [-(N - M + 1) * Cn, V(N + 1, M)]}, {mul, [-(N - M + 1) * Sn, W(N + 1, M)]}]}}
                   end
           end,
    Parts = [Comp(Cn, Sn, N, M) || {N, M, Cn, Sn} <- Terms],
    Acc = [{ax, {mul, [K, {add, [0 | [Ax || {Ax, _, _} <- Parts]]}]}},
           {ay, {mul, [K, {add, [0 | [Ay || {_, Ay, _} <- Parts]]}]}},
           {az, {mul, [K, {add, [0 | [Az || {_, _, Az} <- Parts]]}]}}],
    Rhs = [Sym(vx), Sym(vy), Sym(vz),
           {add, [Sym(ax), {mul, [2 * Omega, Sym(vy)]}, {mul, [Omega * Omega, X]}]},
           {add, [Sym(ay), {mul, [-2 * Omega, Sym(vx)]}, {mul, [Omega * Omega, Y]}]},
           Sym(az)],
    {Base ++ Rec ++ Acc, Rhs, [x, y, z, vx, vy, vz]}.

%% the Jacobi integral of the turning frame, C = |v|^2/2 - Omega^2 (x^2 + y^2)/2 - U(r) (U with the point mass unless
%% Opts central => false), conserved by the motion of jet_system/3
jacobi(Model, Omega, {{X, Y, Z}, {Vx, Vy, Vz}}) ->
    0.5 * (Vx * Vx + Vy * Vy + Vz * Vz) - 0.5 * Omega * Omega * (X * X + Y * Y) - potential(Model, {X, Y, Z}, #{}).

%% the same at P bits, the state as pq_mp numbers (or numbers), U by the exact polynomial form
jacobi_mp(Model, Omega, {{X0, Y0, Z0}, {Vx0, Vy0, Vz0}}, P) ->
    W = P + 32,
    F = fun(V) -> pq_mp:from(V, W) end,
    Add = fun(A, B) -> pq_mp:add(A, B, W) end, Mul = fun(A, B) -> pq_mp:mul(A, B, W) end,
    [X, Y, Z, Vx, Vy, Vz] = [F(V) || V <- [X0, Y0, Z0, Vx0, Vy0, Vz0]],
    #{gm := GM, r := R, n := Nmax} = Model,
    Cb = maps:merge(#{{0, 0} => 1}, maps:get(c, Model, #{})), Sb = maps:get(s, Model, #{}),
    H = harmonic_polys(Nmax),
    R2 = Add(Add(Mul(X, X), Mul(Y, Y)), Mul(Z, Z)),
    Rr = pq_mp:sqrt(R2, W),
    Ev = fun(Poly) -> maps:fold(fun([A, B, C], Co, Acc) ->
                                        {Nn, Dd} = case Co of {_, _} -> Co; _ -> {Co, 1} end,
                                        Add(Acc, Mul(F({Nn, Dd}), Mul(pw(X, A, W), Mul(pw(Y, B, W), pw(Z, C, W)))))
                                end, F(0), Poly) end,
    U = lists:foldl(fun({N, M}, Acc) ->
                            {Pn, Qn} = normalisation(N, M), Nf = pq_mp:sqrt(F({Pn, Qn}), W),
                            {Hp, Gp} = maps:get({N, M}, H),
                            % (GM/R) (R/r)^(n+1) (C h + S g) / r^n
                            T = Add(Mul(Mul(Nf, F(maps:get({N, M}, Cb, 0))), Ev(Hp)), Mul(Mul(Nf, F(maps:get({N, M}, Sb, 0))), Ev(Gp))),
                            Scale = pq_mp:divide(pw(F(R), N + 1, W), pw(Rr, 2 * N + 1, W), W),
                            Add(Acc, Mul(Scale, T))
                    end, F(0), [{N, M} || N <- lists:seq(0, Nmax), M <- lists:seq(0, N), N =/= 1]),
    Upot = Mul(pq_mp:divide(F(GM), F(R), W), U),
    Half = F({1, 2}),
    Kin = Mul(Half, Add(Add(Mul(Vx, Vx), Mul(Vy, Vy)), Mul(Vz, Vz))),
    Cen = Mul(Mul(Half, Mul(F(Omega), F(Omega))), Add(Mul(X, X), Mul(Y, Y))),
    pq_mp:from(pq_mp:sub(pq_mp:sub(Kin, Cen, W), Upot, W), P).

pw(_, 0, W) -> pq_mp:from(1, W);
pw(X, K, W) -> pq_mp:mul(X, pw(X, K - 1, W), W).

%%% Exact: the polynomials h_nm, g_nm (V_nm = R^(n+1) h_nm / r^(2n+1), W_nm likewise with g_nm)

%% #{{N, M} => {H, G}}, H and G pq_sym_gcd polynomials in [x, y, z] (exponent lists [a, b, c]) with rational
%% coefficients, for n =< Nmax: h_00 = 1, g_00 = 0; h_mm = (2m-1)(x h - y g), g_mm = (2m-1)(x g + y h) (of (m-1, m-1));
%% h_nm = ((2n-1) z h_(n-1,m) - (n+m-1) r^2 h_(n-2,m)) / (n-m), likewise g
harmonic_polys(Nmax) ->
    X = #{[1, 0, 0] => 1}, Y = #{[0, 1, 0] => 1}, Zp = #{[0, 0, 1] => 1},
    R2 = #{[2, 0, 0] => 1, [0, 2, 0] => 1, [0, 0, 2] => 1},
    One = #{[0, 0, 0] => 1},
    lists:foldl(fun(M, Acc) ->
                        Acc1 = case M of
                                   0 -> Acc#{{0, 0} => {One, #{}}};
                                   _ ->
                                       {H, G} = maps:get({M - 1, M - 1}, Acc),
                                       Acc#{{M, M} => {pscale(psub(pmul(X, H), pmul(Y, G)), {2 * M - 1, 1}),
                                                       pscale(padd(pmul(X, G), pmul(Y, H)), {2 * M - 1, 1})}}
                               end,
                        lists:foldl(fun(N, A) ->
                                            {H1, G1} = maps:get({N - 1, M}, A),
                                            {H2, G2} = maps:get({N - 2, M}, A, {#{}, #{}}),
                                            Step = fun(P1, P2) -> pscale(psub(pscale(pmul(Zp, P1), {2 * N - 1, 1}),
                                                                              pscale(pmul(R2, P2), {N + M - 1, 1})), {1, N - M}) end,
                                            A#{{N, M} => {Step(H1, H2), Step(G1, G2)}}
                                    end, Acc1, lists:seq(M + 1, Nmax))
                end, #{}, lists:seq(0, Nmax)).

pmul(A, B) -> pq_sym_gcd:mul(A, B).
padd(A, B) -> maps:filter(fun(_, C) -> C =/= 0 end,
                          maps:fold(fun(K, V, Acc) -> Acc#{K => cn(qadd(qq(maps:get(K, Acc, 0)), qq(V)))} end, A, B)).
psub(A, B) -> padd(A, pscale(B, {-1, 1})).
pscale(P, Q) -> maps:filter(fun(_, C) -> C =/= 0 end, maps:map(fun(_, C) -> cn(qmul(qq(C), Q)) end, P)).

fact(0) -> 1;
fact(N) -> N * fact(N - 1).
qq(A) when is_integer(A) -> {A, 1};
qq(Q) -> Q.
cn(Q) -> case qn(Q) of {X, 1} -> X; R -> R end.
qn({A, B}) when B < 0 -> qn({-A, -B});
qn({A, B}) -> G = max(1, gcd(abs(A), B)), {A div G, B div G}.
qadd({A, B}, {C, D}) -> qn({A * D + C * B, B * D}).
qmul({A, B}, {C, D}) -> qn({A * C, B * D}).
gcd(A, 0) -> A;
gcd(A, B) -> gcd(B, A rem B).
