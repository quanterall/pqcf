%% gamma gamma -> gamma Z at one loop in the Standard Model: the helicity amplitudes and the polarised cross sections.
%% The convolution with photon beams is pq_lbl's (option final => az). Double precision.
%%
%% The amplitudes are those of Gounaris, Layssac, Porfyriadis and Renard (https://arxiv.org/abs/hep-ph/9904450,
%% appendix A; after Jikia and Tkabladze, and Glover and van der Bij). Photon 3 and the Z are the final particles,
%% t = (p1 - p3)^2, u = (p1 - p4)^2, s + t + u = MZ^2; nine amplitudes give all 24 by Bose symmetry and parity.
%% A W loop couples with alpha^2 cW/sW, a fermion loop with alpha^2 Nc Qf^3 gV, gV = (t3 - 2 Qf sW^2)/(2 sW cW), and
%% sW^2 = 1 - MW^2/MZ^2; the axial coupling does not contribute (charge conjugation).
%%
%% Each amplitude is A = gauge part + 2 k {...}, the same {...} for every particle, with
%%   W:        k = MZ^2/MW^2 - 6, the gauge part as published;
%%   fermion:  published as x_f A_W - x_f (..) G_f with x_f = 4 m^2/(MZ^2 - 6 m^2), k = 4/x_f. The pole at
%%             MZ^2 = 6 m^2 cancels, exactly (examples/lean/certificates/light_by_light_z.lean), and what is left is
%%             used here:
%%               ++++  -4 (s1/s) E(t,u) + 8 m^2 (s1 - 2 m^2) F
%%               +-+-  -4 (s/s1) E(s,t) + 8 m^2 (s u/s1 - 2 m^2) F
%%               +---  (MZ^2 u/(s1 t)) (-4 E(s,u) + 8 m^2 t F)
%%               +-+0  sqrt2 pt (MZ s/(s1 u)) (-4 E(s,t) + 8 m^2 u F),
%%             and 0 for the others. The last needs sqrt(2 t s/u) in the paper's (A.31) read as sqrt2 pt s/u, which is
%%             negative: only then does the pole cancel.
%% In +-+0 the published {2 MW^2/s1 [C0(t) + C0(u) - ..]} has a sign misprint and is C0(t) - C0(u) here: with the plus a
%% heavy loop's amplitude does not vanish as 1/m^4 (it stays constant, and so breaks decoupling), with the minus it does,
%% as the other eleven do as published (pq_lbl_z_tests).
%% s1 = s - MZ^2 (t1, u1 likewise), F = D(s,t) + D(s,u) + D(t,u),
%% E(t,u) = t C0(t) + u C0(u) + t1 CZ(t) + u1 CZ(u) - t u D(t,u), pt = sqrt(t u/s).
-module(pq_lbl_z).
-export([amplitudes/2, amplitudes/3, cross_sections/2, cross_sections/3]).

-import(pq_loop64, [b0/2, c0/2, c0/3, d0/4, lin/1, cadd/2, csub/2, cscale/2, cmul/2, conj/1, csum/1]).

-define(GEV2_FB, 3.8937937e11).
-define(PI, 3.141592653589793).
-define(KEYS, [pppp, pppm, ppmp, ppmm, ppp0, ppm0, pmpm, pmmp, pmmm, pmpp, pmp0, pmm0]).

amplitudes(S, T) -> amplitudes(S, T, pq_lbl:parameters()).

%% keys: the helicities of photon 1, photon 2, photon 3 and the Z (p, m, 0)
-spec amplitudes(number(), number(), pq_lbl:parameters()) -> #{atom() => pq_loop64:cx()}.
amplitudes(S0, T0, #{alpha := Al, mz := Mz, fermions := Fs} = Par) ->
    S = float(S0), T = float(T0), P2 = Mz * Mz, U = P2 - S - T,
    S > P2 andalso T < 0 andalso U < 0 orelse error({pq_lbl_z, {not_physical, S0, T0}}),
    % sW^2 from the W mass, or given
    Sw2 = case Par of #{sw2 := X} -> X; #{mw := Mw} when is_number(Mw) -> 1 - Mw * Mw / P2 end,
    SwCw = math:sqrt(Sw2 * (1 - Sw2)),
    W = case maps:get(mw, Par, none) of
            none -> [];
            MwL -> [{(1 - Sw2) / SwCw, loop(w, S, T, U, P2, MwL * MwL)}]
        end,
    Loops = W ++ [{Nc * Q * Q * Q * (0.5 - 2 * Q * Sw2) / (2 * SwCw), loop(f, S, T, U, P2, M * M)} || {M, Nc, Q} <- Fs],
    maps:from_list([{K, cscale(Al * Al, lin([{C, maps:get(K, A)} || {C, A} <- Loops]))} || K <- ?KEYS]).

%% one particle's A for the twelve
loop(Kind, S, T, U, P2, M) ->
    I = #{m => M, p2 => P2, s => inv(S, P2, M), t => inv(T, P2, M), u => inv(U, P2, M),
          st => d0(S, T, P2, M), su => d0(S, U, P2, M), tu => d0(T, U, P2, M)},
    J = #{t := Ti, u := Ui, st := St, su := Su} = I,
    Swap = J#{t := Ui, u := Ti, st := Su, su := St},            % t <-> u
    #{pppp => pppp(Kind, I), pppm => pppm(Kind, I), ppmp => ppmp(Kind, I), ppmm => ppmm(Kind, I),
      ppp0 => ppp0(Kind, I), ppm0 => ppm0(Kind, I),
      pmpm => pmpm(Kind, I), pmmp => pmpm(Kind, Swap),
      pmmm => pmmm(Kind, I), pmpp => pmmm(Kind, Swap),
      pmp0 => pmp0(Kind, I), pmm0 => pmp0(Kind, Swap)}.

%% {v, v - MZ^2, BZ(v) = B0(v) - B0(MZ^2), C0(v), CZ(v)}
inv(V, P2, M) -> {V, V - P2, csub(b0(V, M), b0(P2, M)), c0(V, M), c0(V, P2, M)}.

f(#{st := A, su := B, tu := C}) -> cadd(A, cadd(B, C)).
e({T, T1, _, Ct, Zt}, {U, U1, _, Cu, Zu}, D) -> lin([{T, Ct}, {U, Cu}, {T1, Zt}, {U1, Zu}, {-T * U, D}]).

k2(w, #{m := M, p2 := P2}) -> 2 * (P2 / M - 6);
k2(f, _) -> 8.

pppp(Kind, #{m := M, p2 := P2, s := {S, S1, _, C0s, _}, t := {T, T1, Bt, _, Zt} = Ti, u := {U, U1, Bu, _, Zu} = Ui,
             tu := Dtu} = I) ->
    E = e(Ti, Ui, Dtu), F = f(I),
    Gauge = case Kind of
                w -> [{16 * S1 / S, E}, {4 * (2 * (S - 4 * M) * S1 - M * (P2 - 6 * M)), F}];
                f -> [{-4 * S1 / S, E}, {8 * M * (S1 - 2 * M), F}]
            end,
    B = lin([{(T * U + M * (S + S1)) / (S * S1), E}, {-2 * M * T * U / S1, Dtu}, {-2 * M * P2 / S1, C0s},
             {-(S + P2) * T * U / (S1 * T1 * U1), one},
             {-2 * M * P2 * S / (S1 * T1), Zt}, {(2 * T + S) / S1 - P2 * P2 * S / (S1 * T1 * T1), Bt},
             {-2 * M * P2 * S / (S1 * U1), Zu}, {(2 * U + S) / S1 - P2 * P2 * S / (S1 * U1 * U1), Bu}]),
    lin(Gauge ++ [{k2(Kind, I), B}]).

pppm(Kind, #{m := M, p2 := P2, s := {S, S1, _, C0s, Zs}, t := {T, T1, Bt, C0t, Zt} = Ti, u := {U, U1, Bu, C0u, Zu} = Ui,
             st := Dst, su := Dsu, tu := Dtu} = I) ->
    B = lin([{-2 * M * M, f(I)}, {-P2 * T * U / (S * S * S1), e(Ti, Ui, Dtu)},
             {M * (4 * P2 - S) * T * U / (S * S1), Dtu}, {-M * S * (U * U + T * T) / (S1 * T * U), C0s},
             {-M * S1 * S1 / (U * T), Zs}, {(S + P2) * T * U / (S1 * T1 * U1), one},
             {M * ((P2 * U - S * T) * S / (S1 * T1 * U) + (2 * P2 * U - S * U1) / (S1 * S)), Zt},
             {-M * (2 * P2 * U + S * T) * T / (S * U * S1), C0t}, {-M * S * T / U, Dst},
             {M * ((P2 * T - S * U) * S / (S1 * U1 * T) + (2 * P2 * T - S * T1) / (S1 * S)), Zu},
             {-M * (2 * P2 * T + S * U) * U / (S * T * S1), C0u}, {-M * S * U / T, Dsu},
             {P2 * (2 * T1 - S) * U * T / (S * S1 * T1 * T1), Bt}, {P2 * (2 * U1 - S) * U * T / (S * S1 * U1 * U1), Bu}]),
    cscale(k2(Kind, I), B).

ppmp(Kind, #{m := M, s := {S, S1, _, C0s, Zs}, t := {T, T1, _, C0t, Zt}, u := {U, U1, _, C0u, Zu},
             st := Dst, su := Dsu, tu := Dtu} = I) ->
    B = lin([{-2 * M * M, f(I)}, {1, one}, {-M * T * U / S1, Dtu}, {-M * S * (U * U + T * T) / (S1 * T * U), C0s},
             {-M * S1 * S1 / (U * T), Zs}, {-M * T * S / U, Dst}, {-M * (U * U + S1 * S1) / (S1 * U), C0t},
             {-M * T * T1 / (S1 * U), Zt}, {-M * S * U / T, Dsu}, {-M * (T * T + S1 * S1) / (S1 * T), C0u},
             {-M * U * U1 / (S1 * T), Zu}]),
    cscale(k2(Kind, I), B).

ppmm(Kind, #{m := M, p2 := P2, s := {S, S1, _, C0s, _}, t := Ti, u := Ui, tu := Dtu} = I) ->
    cscale(k2(Kind, I), lin([{1, one}, {-2 * M * M, f(I)}, {-M * P2 / (S * S1), e(Ui, Ti, Dtu)}, {-2 * M * P2 / S1, C0s}])).

pmpm(Kind, #{m := M, p2 := P2, s := {S, S1, Bs, _, _} = Si, t := {T, T1, Bt, _, Zt} = Ti, u := {U, _, _, _, _} = Ui,
             st := Dst, tu := Dtu} = I) ->
    Est = e(Si, Ti, Dst), F = f(I),
    Gauge = case Kind of
                w -> [{16 * S / S1, Est}, {4 * (2 * S * U * (U - 4 * M) / S1 - M * (P2 - 6 * M)), F}];
                f -> [{-4 * S / S1, Est}, {8 * M * (S * U / S1 - 2 * M), F}]
            end,
    B = lin([{S * T / (U * U) + 2 * M / U, Est}, {-2 * M * S * T / U, Dst}, {-M * P2 / (S * S1), e(Ui, Ti, Dtu)},
             {-2 * M * P2 * (2 * T1 + S) / (S1 * T1), Zt}, {S * (S1 - T) / (S1 * U), Bs},
             {-S * T * (2 * S1 * T1 + T * U) / (S1 * U * T1 * T1), Bt}, {-S * T / (S1 * T1), one}]),
    lin(Gauge ++ [{k2(Kind, I), B}]).

pmmm(Kind, #{m := M, p2 := P2, s := {S, S1, _, C0s, Zs} = Si, t := {T, T1, _, C0t, Zt}, u := {U, U1, Bu, C0u, Zu} = Ui,
             st := Dst, su := Dsu, tu := Dtu} = I) ->
    Esu = e(Si, Ui, Dsu), F = f(I), G = P2 * U / (S1 * T),
    Gauge = case Kind of
                w -> [{16 * G, Esu}, {-8 * G * T * (4 * M - T), F}];
                f -> [{-4 * G, Esu}, {8 * G * M * T, F}]
            end,
    B = lin([{M * (S * U / T + 2 * M), Dsu}, {M * (S * T / U + 2 * M), Dst}, {M * (T * U / S1 + 2 * M), Dtu},
             {M * S * S1 / (U * T), C0s}, {M * U * U / (S1 * T), C0u}, {M * (U * U + S1 * S1) / (S1 * U), C0t},
             {M * (U * U + T * T) / (U * T), Zs}, {M * (2 * P2 * T * T + U1 * (T * T1 + S * S1)) / (S1 * U1 * T), Zu},
             {M * T * T1 / (S1 * U), Zt}, {P2 * T * U / (S1 * U1 * U1), Bu}, {-S * U / (S1 * U1), one}]),
    lin(Gauge ++ [{-k2(Kind, I), B}]).

ppp0(Kind, #{m := M, p2 := P2, s := {S, S1, _, C0s, _}, t := {T, T1, Bt, C0t, Zt} = Ti, u := {U, U1, Bu, C0u, Zu} = Ui,
             st := Dst, su := Dsu, tu := Dtu} = I) ->
    Df = T - U,
    B = lin([{Df * 3 * M / S1, Dtu}, {-Df / (S * S1), e(Ti, Ui, Dtu)}, {Df * 2 * M * S / (S1 * T * U), C0s},
             {Df * 2 * S / (S1 * T1 * U1), one},
             {M * S / U, Dst}, {2 * M / S1, C0t}, {2 * M * (2 * S * S - T1 * T1) / (S1 * T1 * U), Zt},
             {2 * (2 * T1 * T + P2 * U) / (S1 * T1 * T1), Bt},
             {-M * S / T, Dsu}, {-2 * M / S1, C0u}, {-2 * M * (2 * S * S - U1 * U1) / (S1 * U1 * T), Zu},
             {-2 * (2 * U1 * U + P2 * T) / (S1 * U1 * U1), Bu}]),
    cscale(long(I) * k2(Kind, I) / 2, B).

ppm0(Kind, #{m := M, s := {S, S1, _, C0s, _}, t := {T, T1, _, C0t, Zt}, u := {U, U1, _, C0u, Zu},
             st := Dst, su := Dsu, tu := Dtu} = I) ->
    B = lin([{(T - U) / S1, Dtu}, {-(T - U) * 2 * S / (S1 * U * T), C0s}, {-S / U, Dst}, {2 / S1, C0t},
             {-2 * T1 / (S1 * U), Zt}, {S / T, Dsu}, {-2 / S1, C0u}, {2 * U1 / (S1 * T), Zu}]),
    cscale(long(I) * M * k2(Kind, I) / 2, B).

pmp0(Kind, #{m := M, p2 := P2, s := {S, S1, Bs, C0s, _} = Si, t := {T, T1, Bt, C0t, Zt} = Ti, u := {U, U1, _, C0u, Zu},
             st := Dst, su := Dsu, tu := Dtu} = I) ->
    Est = e(Si, Ti, Dst), F = f(I),
    Gauge = case Kind of
                w -> [{8 * S / S1 * (U - 4 * M), F}, {16 * S / (S1 * U), Est}];
                f -> [{8 * M * S / S1, F}, {-4 * S / (S1 * U), Est}]
            end,
    B = lin([{M * (T - U) / S1, Dtu}, {M * S / T, Dsu}, {3 * M * S / U, Dst},
             {2 * M / S1, C0t}, {-2 * M / S1, C0u}, {-2 * M * S / (U * T), C0s}, {2 * M * U1 / (S1 * T), Zu},
             {2 * M / S1 * (T1 / U - 2 * U / T1), Zt}, {-S / (U * U), Est}, {2 * S / (S1 * U), Bs},
             {-2 * (1 / U + P2 * U / (S1 * T1 * T1)), Bt}, {2 * S / (S1 * T1), one}]),
    cscale(long(I), lin(Gauge ++ [{k2(Kind, I) / 2, B}])).

%% sqrt2 pt MZ
long(#{p2 := P2, s := {S, _, _, _, _}, t := {T, _, _, _, _}, u := {U, _, _, _, _}}) -> math:sqrt(2 * T * U / S * P2).

%%% Cross sections

cross_sections(S, C) -> cross_sections(S, C, pq_lbl:parameters()).

%% dsigma/dcos theta* in fb, theta* the angle between photon 1 and photon 3 (hep-ph/9904450, eqs. (12)-(20)); s3 and s23
%% go with one beam's linear polarisation, s3p and s23p with the other's (see pq_lbl)
-spec cross_sections(number(), number(), pq_lbl:parameters()) -> #{atom() => float()}.
cross_sections(S, C, #{mz := Mz} = Par) ->
    Beta = 1 - Mz * Mz / S,
    #{pppp := A, pppm := B, ppmp := D, ppmm := E, ppp0 := L, ppm0 := K,
      pmpp := PP, pmpm := PM, pmmp := MP, pmmm := MM, pmp0 := P0, pmm0 := M0} = amplitudes(S, -S * Beta * (1 - C) / 2, Par),
    Neg = fun(Z) -> cscale(-1, Z) end,
    % by the final helicities ++, +-, -+, --, +0, -0; parity: F(-l) = (-1)^(1 - l4) F(l)
    HPP = [A, B, D, E, L, K], HPM = [PP, PM, MP, MM, P0, M0],
    HMP = [MM, MP, PM, PP, Neg(M0), Neg(P0)], HMM = [E, D, B, A, Neg(K), Neg(L)],
    N = ?GEV2_FB * Beta / (64 * ?PI * S),
    Dot = fun(V, W) -> csum([cmul(X, conj(Y)) || {X, Y} <- lists:zip(V, W)]) end,
    {P2, _} = Dot(HPP, HPP), {M2, _} = Dot(HPM, HPM), {S3, S23p} = Dot(HPP, HMP), {S3p, S23} = Dot(HPP, HPM),
    {S33, _} = Dot(HPM, HMP), {S33p, _} = Dot(HPP, HMM),
    #{s0 => N * (P2 + M2), s22 => N * (P2 - M2), s3 => -2 * N * S3, s3p => -2 * N * S3p, s33 => N * S33,
      s33p => N * S33p, s23 => 2 * N * S23, s23p => 2 * N * S23p}.
