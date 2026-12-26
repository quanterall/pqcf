%% gamma gamma -> Z Z at one loop in the Standard Model: the helicity amplitudes and the polarised cross sections. The
%% convolution with photon beams is pq_lbl's (option final => zz). Double precision.
%%
%% The amplitudes are those of Gounaris, Porfyriadis and Renard (https://arxiv.org/abs/hep-ph/9909243, appendix A; after
%% Jikia, and Glover and van der Bij): t = (p1 - p3)^2, u = (p1 - p4)^2, s + t + u = 2 MZ^2, b = sqrt(1 - 4 MZ^2/s). Eight
%% functions give all 36 by b -> -b, Bose symmetry and parity. Each is built on that of a scalar loop, A^S(m):
%%   W         (alpha^2/sW^2) [(12 cW^4 - 4 cW^2 + 1)/(4 cW^2) A^S(MW) + delta^W]
%%   fermion   alpha^2 Nc Q^2 [gV^2 (-2 A^S + delta^v) + gA^2 (-2 A^S + delta^a)],
%%             gV = (t3 - 2 Q sW^2)/(2 sW cW), gA = t3/(2 sW cW)
%%   Higgs     the pole in s of gamma gamma -> h -> Z Z through a W or fermion loop,
%% with sW^2 = 1 - MW^2/MZ^2.
-module(pq_lbl_zz).
-export([amplitudes/2, amplitudes/3, cross_sections/2, cross_sections/3, loop/5]).

-import(pq_loop64, [b0/2, c0/2, c0/3, c0/4, d0_adjacent/4, d0_opposite/4, lin/1,
                    cadd/2, csub/2, cscale/2, cmul/2, conj/1, csum/1]).

-define(GEV2_FB, 3.8937937e11).
-define(PI, 3.141592653589793).
-define(KEYS, [pppp, ppmm, pppm, ppmp, ppp0, pp0p, ppm0, pp0m, pp00, pmpp, pmmm, pmpm, pmmp, pmp0, pm0p, pmm0, pm0m, pm00]).

amplitudes(S, T) -> amplitudes(S, T, pq_lbl:parameters()).

%% keys: the helicities of photon 1, photon 2 and the two Z (p, m, 0)
-spec amplitudes(number(), number(), pq_lbl:parameters()) -> #{atom() => pq_loop64:cx()}.
amplitudes(S0, T0, #{alpha := Al, mz := Mz, mw := Mw, mh := Mh, fermions := Fs}) ->
    S = float(S0), T = float(T0), P2 = Mz * Mz, U = 2 * P2 - S - T,
    S > 4 * P2 andalso T * U > P2 * P2 andalso T < 0 orelse error({pq_lbl_zz, {not_physical, S0, T0}}),
    Cw2 = Mw * Mw / P2, Sw2 = 1 - Cw2,
    Ga2 = 1 / (16 * Sw2 * Cw2),
    Loops = [{1 / Sw2, loop({w, Cw2}, S, T, P2, Mw * Mw)}
             | [begin
                    V = 1 - 4 * Q * Sw2,
                    {Nc * Q * Q * Ga2, loop({f, V * V}, S, T, P2, M * M)}
                end || {M, Nc, Q} <- Fs]],
    Higgs = higgs(S, P2, Mh * Mh, [{w, 1.0, Mw * Mw} | [{f, Nc * Q * Q, M * M} || {M, Nc, Q} <- Fs]], Sw2 * Cw2),
    maps:from_list([{K, cscale(Al * Al, cadd(lin([{C, maps:get(K, A)} || {C, A} <- Loops]), maps:get(K, Higgs, {0.0, 0.0})))}
                    || K <- ?KEYS]).

%% the s-channel Higgs, without its width: s >= 4 MZ^2 is far above MH
higgs(S, P2, Mh2, Parts, Sc) ->
    H = csum([cscale(N, form(Kind, 4 * M / S, 2 * Mh2 / S, cscale(-S / 2, c0(S, M)))) || {Kind, N, M} <- Parts]),
    A = cscale(-S / (2 * Sc * (S - Mh2)), H),
    B2 = 1 - 4 * P2 / S,
    #{pppp => A, ppmm => A, pp00 => cscale(-(1 + B2) / (1 - B2), A)}.
form(w, Tau, R, F) -> lin([{R + 3 * Tau, one}, {3 * Tau * (8 / 3 - R / 3 - Tau), F}]);
form(f, Tau, _, F) -> lin([{-2 * Tau, one}, {-2 * Tau * (1 - Tau), F}]).

%% One particle's 18 functions: scalar, {w, cW^2} (over alpha^2/sW^2), {f, V2} (over alpha^2 gA^2 Nc Q^2, V2 = gV^2/gA^2)
-spec loop(scalar | {w, float()} | {f, float()}, float(), float(), float(), float()) -> #{atom() => pq_loop64:cx()}.
loop(Kind, S, T, P2, M) ->
    U = 2 * P2 - S - T, B = math:sqrt(1 - 4 * P2 / S),
    Bz = b0(P2, M),
    Inv = fun(V) -> {V, V - P2, csub(b0(V, M), Bz), c0(V, P2, M), d0_adjacent(S, V, P2, M)} end,
    I = #{s => S, z => P2, m => M, b => B, s4 => S - 4 * P2, s2 => S - 2 * P2, y => T * U - P2 * P2,
          c0 => c0(S, M), czz => c0(S, P2, P2, M), bs => csub(b0(S, M), Bz), dtu => d0_opposite(T, U, P2, M),
          t => Inv(T), u => Inv(U)},
    #{t := Ti, u := Ui} = I,
    X = I#{t := Ui, u := Ti},                               % t <-> u
    A = fun(K, J) -> amp(Kind, K, J) end, Neg = fun(J) -> J#{b := -B} end,
    #{pppp => A(pppp, I), ppmm => A(pppp, Neg(I)), pppm => A(pppm, I), ppmp => A(pppm, X),
      ppp0 => A(ppp0, I), pp0p => A(ppp0, X), ppm0 => A(ppp0, Neg(I)), pp0m => A(ppp0, Neg(X)), pp00 => A(pp00, I),
      pmpp => A(pmpp, I), pmmm => A(pmpp, Neg(I)), pmpm => A(pmpm, I), pmmp => A(pmpm, X),
      pmp0 => A(pmp0, I), pm0p => A(pmp0, X), pmm0 => cscale(-1, A(pmp0, Neg(I))), pm0m => cscale(-1, A(pmp0, Neg(X))),
      pm00 => A(pm00, I)}.

amp(Kind, K, #{s := S, z := Z, y := Y} = I) ->
    Long = case K of ppp0 -> math:sqrt(S * Z / (2 * Y)); pmp0 -> math:sqrt(S * Z / (2 * Y)); _ -> 1.0 end,
    A = scalar(K, I),
    cscale(Long, case Kind of
                     scalar -> A;
                     {w, C} -> lin([{(12 * C * C - 4 * C + 1) / (4 * C), A}, {1, w(K, C, I)}]);
                     {f, V2} -> lin([{-2 * (V2 + 1), A}, {V2, v(K, I)}, {1, a(K, I)}])
                 end).

%% Part(b, t's integrals) + Sign Part(b', u's), b' = b or -b
sym(F, #{b := B, t := T, u := U}) -> F(B, T) ++ F(B, U).
anti(F, #{b := B, t := T, u := U}) -> F(B, T) ++ neg(F(B, U)).
flip(F, #{b := B, t := T, u := U}) -> F(B, T) ++ F(-B, U).
antiflip(F, #{b := B, t := T, u := U}) -> F(B, T) ++ neg(F(-B, U)).
neg(L) -> [{-K, X} || {K, X} <- L].

ft(#{t := {_, _, _, _, A}, u := {_, _, _, _, B}, dtu := C}) -> cadd(A, cadd(B, C)).
e1(S, {T, T1, _, Zt, Dt}) -> lin([{2 * T1, Zt}, {-S * T, Dt}]).
e2(#{y := Y, t := {_, T1, _, Zt, _}, u := {_, U1, _, Zu, _}, dtu := D}) -> lin([{2 * T1, Zt}, {2 * U1, Zu}, {-Y, D}]).

%%% The scalar loop, (A.29)-(A.36)

scalar(pppm, #{s := S, z := Z, m := M, s4 := S4, s2 := S2, y := Y, c0 := C, czz := Czz, dtu := Dtu,
               t := {_, T1, _, _, _}, u := {_, U1, _, _, _}} = I) ->
    lin([{-4 * S2 * Y / (T1 * U1 * S4), one}, {4 * S2 * M * (S * S4 - 2 * Y) / (S4 * Y), C}, {4 * S * S4 * M / Y, Czz},
         {8 * M * M, ft(I)}, {4 * (Z * Y - M * S * S4) / (S * S * S4), e2(I)}, {-8 * Z * M * Y / (S * S4), Dtu}]
        ++ sym(fun(_, {T, T_1, Bt, Zt, Dt} = Ti) ->
                       [{-4 * M * T / Y, e1(S, Ti)}, {-8 * M * (1 + Z * S2 / (S4 * T_1)), Zt},
                        {-4 * Z * Y / (S4 * T_1 * T_1) * (2 * T / S - 1), Bt}, {-8 * Z * Z * M / S4, Dt}]
               end, I));
scalar(pppp, #{s := S, z := Z, m := M, b := B0, s4 := S4, s2 := S2, y := Y, c0 := C, dtu := Dtu,
               t := {T0, T1, _, _, _}, u := {U0, U1, _, _, _}} = I) ->
    Sum = T0 + U0, G = S2 + B0 * S,
    lin([{4 * (Z * (2 * Y - S * S4) + B0 * S * Y) / (S4 * T1 * U1), one}, {16 * Z * M / S4, C}, {8 * M * M, ft(I)},
         {8 * Y * M / (S * S4) * G, Dtu}, {-2 * (G * Y - 4 * S * Z * M) / (S * S * S4), e2(I)}]
        ++ sym(fun(_, {T, T_1, Bt, Zt, Dt}) ->
                       [{8 * M * Z * Z / S4, Dt},
                        {-2 * G * (2 * Z * Y + T_1 * (2 * T_1 + S) * (T + Z)) / (S4 * S * T_1 * T_1), Bt},
                        {-8 * M * (T_1 * (2 * T - Sum) + Y) * G / (S4 * T_1 * S), Zt}]
               end, I));
scalar(pmpp, #{s := S, z := Z, m := M, s4 := S4, s2 := S2, y := Y, c0 := C, czz := Czz,
               t := {_, T1, _, _, _}, u := {_, U1, _, _, _}} = I) ->
    G = (S4 * M + Z * Z) / (S4 * Y),
    lin([{-4 * S2 * Y / (S4 * T1 * U1), one}, {4 * G * S * S2, C}, {4 * G * (S * S4 - 2 * Y), Czz},
         {-4 * M * S2 / (S * S4), e2(I)}, {8 * M * M, ft(I)}]
        ++ sym(fun(_, {T, T_1, Bt, Zt, Dt} = Ti) ->
                       [{4 * Z * (Y + 2 * T * Z) / (S4 * T_1 * T_1), Bt}, {-8 * M * S2 * T / (S4 * T_1), Zt},
                        {8 * M * Z * Z / S4, Dt}, {-4 * T * G, e1(S, Ti)}]
               end, I));
scalar(pm00, #{s := S, z := Z, m := M, s4 := S4, s2 := S2, y := Y, c0 := C, czz := Czz, dtu := Dtu,
               t := {T0, T1, _, _, _}, u := {U0, U1, _, _, _}} = I) ->
    lin([{-16 * Z * Y / (S4 * T1 * U1), one}, {2 * S * S * S2 * Z / (S4 * Y), C},
         {2 * S * Z / (S4 * Y) * (S * S4 - 2 * Y), Czz},
         {-4 * (T0 - U0) * (T0 - U0) * Z * M / (S * S4), Dtu}]
        ++ sym(fun(_, {T, T_1, Bt, Zt, Dt} = Ti) ->
                       [{-8 * Z / (S4 * T_1 * T_1) * (T * T + Z * Z), Bt}, {32 * M * Z * Y / (S4 * S * T_1), Zt},
                        {4 * S * Z * M / S4, Dt}, {-2 * S * T * Z / (S4 * Y), e1(S, Ti)}]
               end, I));
scalar(pp00, #{s := S, z := Z, m := M, s4 := S4, y := Y, c0 := C, dtu := Dtu,
               t := {T0, T1, _, _, _}, u := {U0, U1, _, _, _}} = I) ->
    D2 = (T0 - U0) * (T0 - U0), Sum = T0 + U0,
    lin([{-4 * Z * M * D2 / (S * S4), Dtu}, {16 * Z * Y / (S4 * T1 * U1), one}, {32 * Z * M / S4, C},
         {2 * Z * D2 / (S * S * S4), e2(I)}]
        ++ sym(fun(_, {T, T_1, Bt, Zt, Dt}) ->
                       [{-8 * Z / (S4 * S * T_1 * T_1) * (2 * Z * Y + T_1 * (2 * T - Sum) * (T + Z)), Bt},
                        {32 * Z * Z * M / (S4 * T_1), Zt}, {4 * S * Z * M / S4, Dt}]
               end, I));
scalar(ppp0, #{s := S, z := Z, m := M, b := B0, s4 := S4, y := Y, c0 := C, dtu := Dtu,
               t := {T0, T1, _, _, _}, u := {U0, U1, _, _, _}} = I) ->
    G = -4 * (T0 - U0) / S4, P = 1 + B0,
    lin([{G * P * Y / (T1 * U1), one}, {G * 2 * M, C}, {-G / S * (Y * P / (2 * S) + B0 * M), e2(I)}, {G * P * M * Y / S, Dtu}]
        ++ anti(fun(_, {T, T_1, Bt, Zt, Dt}) ->
                        H = T * T - Z * Z + Y,
                        [{4 / S4 * P * Y / (S * T_1 * T_1) * (S * Z - 2 * T * T_1), Bt}, {8 * M * P * H / (S4 * T_1), Zt},
                         {4 / S4 * M * H, Dt}]
                end, I));
scalar(pmp0, #{s := S, z := Z, m := M, b := B0, s4 := S4, s2 := S2, y := Y, c0 := C, czz := Czz, bs := Bs,
               t := {T0, T1, _, _, _}, u := {U0, U1, _, _, _}} = I) ->
    D = T0 - U0,
    lin([{-4 * (-D - S * B0) * Y / (S4 * T1 * U1), one}, {4 * (-D + S * B0) / S4, Bs},
         {2 * S / (S4 * Y) * (D * (2 * Z * Z - S2 * S2) + B0 * (4 * M * Y + S * (T0 * T0 + U0 * U0))), C},
         {2 * S * S2 / (S4 * Y) * (-D * S4 + B0 * (S * S4 - 2 * Y)), Czz}, {4 * M * D / (S * S4), e2(I)}]
        ++ antiflip(fun(B, {T, T_1, Bt, Zt, _} = Ti) ->
                            [{-4 * (Z * Y - T * T_1 * (T + Z) + B * (Z * Y - T * T_1 * T_1)) / (S4 * T_1 * T_1), Bt},
                             {2 * ((2 * Z * Z + T * S2) * (2 * M * Y + S * T * T) + B * S * T * (4 * M * Y + S * T * T))
                              / (S4 * Y * S * T), e1(S, Ti)},
                             {-8 * M * ((2 * Z * T_1 + S * T) * Y - B * S * S * T * T) / (S * S4 * T * T_1), Zt}]
                    end, I));
scalar(pmpm, #{s := S, z := Z, m := M, b := B0, s4 := S4, s2 := S2, y := Y, c0 := C, czz := Czz, bs := Bs, dtu := Dtu,
               t := {T0, T1, _, _, _}, u := {U0, U1, _, _, _}} = I) ->
    Z2 = Z * Z, G = S4 + B0 * (U0 - T0), Tt = T0 * T0, Uu = U0 * U0, Sum = T0 + U0,
    lin([{4 * (S2 * Y + B0 * Z * S * (U0 - T0)) / (S4 * T1 * U1), one}, {-4 * S2 * (Y - S * G) / (S4 * Y), Bs},
         {4 * S * S2 / (S4 * Y) * ((M + S * (S * S4 - Y + Z2) / (2 * Y)) * G - S * S4 - Z2), C},
         {4 * S / Y * ((M + (Tt * (Tt - Z2 + Y) + Uu * (Uu - Z2 + Y) + 2 * Y * (S2 * S2 - Z2)) / (2 * Y * S4)) * G + Z2 - S2 * S2),
          Czz},
         {8 * M * (M - Z * Y / (S * S4)), Dtu}]
        ++ flip(fun(B, {T, T_1, Bt, Zt, Dt} = Ti) ->
                        T2 = T * T, H = T2 - Z2 + Y, U = Sum - T,
                        [{-2 * T / (S4 * Y * Y) * (2 * M * S4 * Y + S * S4 * T2 - 2 * Z2 * Y - B * S * T * H), e1(S, Ti)},
                         {4 * M / (S4 * Y) * (2 * M * S4 * Y + S * S4 * T2 - 2 * Z2 * Y - 2 * B * S * T * H), Dt},
                         {8 * M / (S4 * T_1) * (Z * (S4 + B * S) - 2 * Z * Y / S - B * S * T * (T2 - Z2) / Y), Zt},
                         {4 * ((Z2 * (T - U) / (S4 * T_1 * T_1) - 0.5) * (1 + B) + Z / S4 * (1 - 2 * Z2 / (T_1 * T_1))
                               + 2 * T * B / S4 - T2 / (Y * S4) * (S4 - B * (T - U))), Bt}]
                end, I)).

%%% What the W adds, (A.40)-(A.47); C2 = cW^2, m = MW^2

w(pppm, _, _) -> {0.0, 0.0};
w(pppp, C2, #{s := S, z := Z, m := M, b := B, s4 := S4, s2 := S2, c0 := C, t := {_, _, _, _, Dt}, u := {_, _, _, _, Du}} = I) ->
    lin([{8 * Z * S * B / S4, C}, {4 * (2 * C2 * S4 * (S2 + B * S) + Z * (S4 + B * S)) / (S * S4), e2(I)},
         {-4 * C2 * (2 * Z * Z + (4 * M - S) * (S2 + B * S)), ft(I)}, {2 * S * Z / S4 * (S4 + B * S2), cadd(Dt, Du)}]);
w(pmpp, _, #{s := S, z := Z, m := M, s4 := S4, s2 := S2, y := Y, c0 := C, czz := Czz} = I) ->
    lin([{4 * S / (S4 * Y) * (S2 * S4 * (4 * M - Z) - 8 * Y * M), C}, {4 * (4 * M - Z) * (S * S4 - 2 * Y) / Y, Czz},
         {8 * M * (4 * M - Z + 2 * Y / S4), ft(I)}]
        ++ sym(fun(_, {T, _, _, _, Dt} = Ti) ->
                       [{4 * (4 * M * (T + Z) * (T + Z) + T * S4 * Z) / (S4 * Y), e1(S, Ti)}, {4 * Z * Y / S4, Dt}]
               end, I));
w(pm00, _, #{s := S, z := Z, m := M, s4 := S4, s2 := S2, y := Y, c0 := C, czz := Czz} = I) ->
    lin([{2 * S / (S4 * Y) * (8 * M * (S2 * S4 - 4 * Y) + S4 * (S2 * S2 - 2 * Y)), C},
         {2 / Y * (S2 + 8 * M) * (S * S4 - 2 * Y), Czz}, {4 * M * (S2 + 8 * M), ft(I)}, {-2 / S4 * (S4 + 16 * M), e2(I)}]
        ++ sym(fun(_, {T, T1, _, Zt, Dt}) ->
                       H = T * T - Z * Z,
                       [{4 * T1 / (S4 * Y) * (8 * M * (Y + (T + Z) * (T + Z)) - S2 * S4 * T), Zt},
                        {2 / (S4 * Y) * (8 * M * (T * T * S * S4 - 2 * Y * T1 * T1)
                                         + S * (H * H - 2 * Z * T * T * S4 - S * T * Y)), Dt}]
               end, I));
w(pp00, _, #{s := S, z := Z, m := M, c0 := C} = I) ->
    lin([{4 * S, C}, {-4 * M * (S + 2 * Z - 8 * M), ft(I)}, {-4 * (4 * M - Z) / S, e2(I)}]);
w(ppp0, _, #{s := S, z := Z, b := B, s4 := S4, y := Y, c0 := C, t := {T0, _, _, _, _}, u := {U0, _, _, _, _}} = I) ->
    G = S4 + B * S,
    lin([{-2 * (T0 - U0) * G / S4, C}, {-(T0 - U0) * G / (S * S4), e2(I)}]
        ++ anti(fun(_, {T, _, _, _, Dt}) -> [{G / S4 * (T * T - Z * Z + Y), Dt}] end, I));
w(pmp0, C2, #{s := S, z := Z, m := M, b := B0, s4 := S4, y := Y, c0 := C, czz := Czz, dtu := Dtu,
              t := {T0, _, _, _, _}, u := {U0, _, _, _, _}} = I) ->
    D = T0 - U0, Sum = T0 + U0,
    lin([{-2 / S4 * ((-D - B0 * S) * S4 + 8 * C2 * S * (-D + B0 * S4)), C}, {16 * C2 * (D - B0 * S), Czz},
         {-64 * C2 * M * B0 * Y / S4, ft(I)}, {8 * C2 / S4 * Y * (-D - B0 * S), Dtu}, {(D + B0 * S) / S, e2(I)}]
        ++ antiflip(fun(B, {T, _, _, _, Dt} = Ti) ->
                            [{-(Sum - 2 * T - B * S) / S4 * (2 * Z * Z + 2 * T * T + S * T - 8 * C2 * Y), Dt},
                             {16 * C2 / S4 * (T + Z) * (1 + B), e1(S, Ti)}]
                    end, I));
w(pmpm, C2, #{s := S, z := Z, m := M, b := B0, s4 := S4, s2 := S2, y := Y, c0 := C, czz := Czz,
              t := {T0, _, _, _, _}, u := {U0, _, _, _, _}} = I) ->
    Sum = T0 + U0,
    lin([{16 * C2 * S * S2 / S4, C}, {16 * C2 * S, Czz},
         {4 * C2 / S4 * (S * (S2 + 4 * M) * (S4 + B0 * (T0 - U0)) - 2 * Y * S2), ft(I)}]
        ++ flip(fun(B, {T, _, _, _, Dt} = Ti) ->
                        [{8 * C2 * (S2 + B * S) / S4, e1(S, Ti)},
                         {2 * Z / S4 * (S * (S4 + B * (2 * T - Sum)) - 2 * Y), Dt}]
                end, I)).

%%% What a fermion's vector (v) and axial (a) coupling adds, (A.54)-(A.69)

v(pppm, _) -> {0.0, 0.0};
v(ppp0, _) -> {0.0, 0.0};
v(pppp, #{s := S, m := M, b := B, s2 := S2} = I) -> cscale(4 * (S2 + S * B), lin([{M, ft(I)}, {-1 / (2 * S), e2(I)}]));
v(pmpp, #{s := S, z := Z, m := M, s4 := S4, s2 := S2, y := Y, c0 := C, czz := Czz} = I) ->
    lin([{-4 * Z / Y * S * (S2 * S4 - 2 * Y) / S4, C}, {-4 * Z / Y * (S * S4 - 2 * Y), Czz}, {-8 * Z * M, ft(I)}]
        ++ sym(fun(_, {T, _, _, _, _} = Ti) -> [{-4 * Z * (T + Z) * (T + Z) / (S4 * Y), e1(S, Ti)}] end, I));
v(pp00, #{s := S, z := Z, m := M} = I) -> lin([{-8 * M * Z, ft(I)}, {4 * Z / S, e2(I)}]);
v(pm00, #{s := S, z := Z, m := M, s4 := S4, s2 := S2, y := Y, c0 := C, czz := Czz} = I) ->
    lin([{-4 * S * Z / (S4 * Y) * (S2 * S4 - 4 * Y), C}, {-4 * Z / Y * (S * S4 - 2 * Y), Czz}, {-8 * Z * M, ft(I)}]
        ++ sym(fun(_, {T, _, _, _, _} = Ti) -> [{-4 * Z / (S4 * Y) * (2 * T * T + S * T + 2 * Z * Z), e1(S, Ti)}] end, I));
v(pmp0, #{s := S, z := Z, m := M, b := B0, s4 := S4, y := Y, c0 := C, czz := Czz,
          t := {T0, _, _, _, _}, u := {U0, _, _, _, _}} = I) ->
    D = T0 - U0,
    lin([{-4 * S / S4 * (D - B0 * S4), C}, {-4 * (D - B0 * S), Czz}, {16 * B0 * M * Y / S4, ft(I)}]
        ++ antiflip(fun(B, {T, _, _, _, _} = Ti) -> [{-4 * (1 + B) * (T + Z) / S4, e1(S, Ti)}] end, I));
v(pmpm, #{s := S, m := M, b := B0, s4 := S4, s2 := S2, c0 := C, czz := Czz,
          t := {T0, _, _, _, _}, u := {U0, _, _, _, _}} = I) ->
    lin([{-4 * S * S2 / S4, C}, {-4 * S, Czz}, {-4 * S * M / S4 * (S4 + B0 * (T0 - U0)), ft(I)}]
        ++ flip(fun(B, Ti) -> [{-2 / S4 * (S2 + B * S), e1(S, Ti)}] end, I)).

a(pppm, _) -> {0.0, 0.0};
a(pppp, #{s := S, m := M, b := B, s4 := S4, s2 := S2, c0 := C, t := {_, _, _, _, Dt}, u := {_, _, _, _, Du}} = I) ->
    lin([{-32 * S * M / S4 * B, C}, {-8 * S * M / S4 * (S4 + B * S2), cadd(Dt, Du)}, {4 * M * (S2 + S * B + 8 * M), ft(I)},
         {-2 / S * (S2 + S * B + 8 * M * (S4 + S * B) / S4), e2(I)}]);
a(pmpp, #{s := S, z := Z, m := M, s4 := S4, s2 := S2, y := Y, c0 := C, czz := Czz, dtu := Dtu} = I) ->
    lin([{8 * S * (S2 * (4 * M - Z) / (2 * Y) + Z / S4), C}, {4 * (S * S4 - 2 * Y) / Y * (4 * M - Z), Czz},
         {8 * M * (4 * M - Z), ft(I)}, {16 * M * Y / S4, Dtu}]
        ++ sym(fun(_, {T, _, _, _, _} = Ti) -> [{-4 / Y * (Z * (T + Z) * (T + Z) / S4 + 4 * M * T), e1(S, Ti)}] end, I));
a(pp00, #{s := S, z := Z, m := M, s2 := S2, c0 := C} = I) ->
    lin([{-8 * M * (Z + 2 * S2 * M / Z), ft(I)}, {-4 / S * (4 * M - Z), e2(I)}, {-16 * M * S / Z, C}]);
a(pm00, #{s := S, z := Z, m := M, s4 := S4, s2 := S2, y := Y, c0 := C, czz := Czz, dtu := Dtu} = I) ->
    G = -8 * M / Z,
    lin([{1, v(pm00, I)}, {8 * Z * M, ft(I)},
         {G * S * (S2 * S2 / Y - 2), C}, {G * S2 * (S * S4 / Y - 2), Czz}, {-G * 4 * Z * Y / S4, Dtu},
         {G * (2 * S2 * M + Z * Z), ft(I)}]
        ++ sym(fun(_, {T, _, _, _, _} = Ti) -> [{G * (T * T + Z * Z) / Y, e1(S, Ti)}] end, I));
a(ppp0, #{s := S, z := Z, m := M, b := B, s4 := S4, c0 := C, t := {T0, _, _, _, _}, u := {U0, _, _, _, _}} = I) ->
    G = -4 * (S4 + B * S) * M / (S4 * Z),
    lin([{G * (U0 - T0) * 2, C}, {G * (U0 - T0) / S, e2(I)}]
        ++ anti(fun(_, {T, T1, _, _, Dt}) -> [{-G * (S * T - 2 * Z * T1), Dt}] end, I));
a(pmp0, #{s := S, z := Z, m := M, b := B, s4 := S4, y := Y, c0 := C, dtu := Dtu,
          t := {T0, _, _, _, _}, u := {U0, _, _, _, _}} = I) ->
    G = -4 * M / (Z * S) * (T0 - U0 + B * S),
    lin([{1, v(pmp0, I)}, {G * 2 * S, C}, {G * (S + 4 * Z) * Y / S4, Dtu}]
        ++ sym(fun(_, Ti) -> [{G, e1(S, Ti)}] end, I));
a(pmpm, #{s := S, m := M, b := B, s4 := S4, y := Y, dtu := Dtu, t := {T0, _, _, _, _}, u := {U0, _, _, _, _}} = I) ->
    lin([{1, v(pmpm, I)}, {8 * S * M / S4 * (S4 + B * (T0 - U0)) - 16 * M * Y / S4, Dtu}]).

%%% Cross sections

cross_sections(S, C) -> cross_sections(S, C, pq_lbl:parameters()).

%% dsigma/dcos theta* in fb for the two identical Z (hep-ph/9909243, eqs. (12)-(18)): integrate over the whole range of
%% cos theta*. The combinations are pq_lbl's
-spec cross_sections(number(), number(), pq_lbl:parameters()) -> #{atom() => float()}.
cross_sections(S, C, #{mz := Mz} = Par) ->
    Beta = math:sqrt(1 - 4 * Mz * Mz / S),
    A = amplitudes(S, Mz * Mz - S / 2 * (1 - Beta * C), Par),
    Get = fun(Ks) -> [maps:get(K, A) || K <- Ks] end,
    % by the final helicities ++, --, 00, +-, -+, and +0, 0+, -0, 0-; parity: F(-l) = (-1)^(l3 - l4) F(l)
    HPP = Get([pppp, ppmm, pp00, pppm, ppmp, ppp0, pp0p, ppm0, pp0m]),
    HPM = Get([pmpp, pmmm, pm00, pmpm, pmmp, pmp0, pm0p, pmm0, pm0m]),
    Minus = fun([Pp, Mm, Oo, Pm, Mp | L]) ->
                    [P0, Op, M0, Om] = [cscale(-1, X) || X <- L],
                    [Mm, Pp, Oo, Mp, Pm, M0, Om, P0, Op]
            end,
    HMP = Minus(HPM), HMM = Minus(HPP),
    N = ?GEV2_FB * Beta / (128 * ?PI * S),
    Dot = fun(V, W) -> csum([cmul(X, conj(Y)) || {X, Y} <- lists:zip(V, W)]) end,
    {P2, _} = Dot(HPP, HPP), {M2, _} = Dot(HPM, HPM), {S3, S23p} = Dot(HPP, HMP), {S3p, S23} = Dot(HPP, HPM),
    {S33, _} = Dot(HPM, HMP), {S33p, _} = Dot(HPP, HMM),
    #{s0 => N * (P2 + M2), s22 => N * (P2 - M2), s3 => -2 * N * S3, s3p => -2 * N * S3p, s33 => N * S33,
      s33p => N * S33p, s23 => 2 * N * S23, s23p => 2 * N * S23p}.
