%% One electron line with three neutral bosons, or a photon and a Higgs-strahlung pair, for massive electrons at tree level:
%% the squared helicity amplitudes of e- e+ -> V1 V2 V3 used by pq_ee_hard.
%%
%% Spinors in the chiral representation, {L1, L2, R1, R2} with real and imaginary parts flattened to eight floats. All
%% polarisation vectors are real (linear polarisations), so a slashed vector acts as a real vector on two-spinors.
%% The amplitude sum_(perm) vbar(p2) ec (kc - p2 + m) eb (p1 - ka + m) ea u(p1) / (Da Dc), Da = ka^2 - 2 p1.ka,
%% Dc = kc^2 - 2 p2.kc, is folded in the middle: psi_a from u, chi_c from v, and vbar .. = bar(chi_c).
-module(pq_ee_line).
-export([three/2, higgs_z/3, u/2, v/2, slash/4, dot/2]).

-type vec() :: {float(), float(), float(), float()}.                              % {t, x, y, z}
-type spinor() :: {float(), float(), float(), float(), float(), float(), float(), float()}.
%% momentum, mass^2 - 2 p1.k, mass^2 - 2 p2.k, {gL, gR}, polarisation vectors
-type boson() :: {vec(), float(), float(), {float(), float()}, [vec()]}.
-export_type([vec/0, spinor/0, boson/0]).

%% the electron along +z with helicity H = 1 | -1, and the positron along -z; E its energy, M its mass
-spec u({float(), float()}, 1 | -1) -> spinor().
u({E, M}, H) ->
    A = math:sqrt(E + math:sqrt(E * E - M * M)), B = M / A,
    case H of 1 -> {B, 0.0, 0.0, 0.0, A, 0.0, 0.0, 0.0}; -1 -> {0.0, 0.0, A, 0.0, 0.0, 0.0, B, 0.0} end.

-spec v({float(), float()}, 1 | -1) -> spinor().
v({E, M}, H) ->
    A = math:sqrt(E + math:sqrt(E * E - M * M)), B = M / A,
    case H of 1 -> {A, 0.0, 0.0, 0.0, -B, 0.0, 0.0, 0.0}; -1 -> {0.0, 0.0, B, 0.0, 0.0, 0.0, -A, 0.0} end.

%% a-slash (gL PL + gR PR) psi
-spec slash(vec(), float(), float(), spinor()) -> spinor().
slash({T, X, Y, Z}, GL, GR, {L1, M1, L2, M2, R1, S1, R2, S2}) ->
    P = T + Z, Q = T - Z,
    {GR * (Q * R1 - X * R2 - Y * S2), GR * (Q * S1 - X * S2 + Y * R2),
     GR * (P * R2 - X * R1 + Y * S1), GR * (P * S2 - X * S1 - Y * R1),
     GL * (P * L1 + X * L2 + Y * M2), GL * (P * M1 + X * M2 - Y * L2),
     GL * (Q * L2 + X * L1 - Y * M1), GL * (Q * M2 + X * M1 + Y * L1)}.

%% (q-slash + m) psi / D
propagate(Q, M, D, {A1, A2, A3, A4, A5, A6, A7, A8} = Psi) ->
    {B1, B2, B3, B4, B5, B6, B7, B8} = slash(Q, 1.0, 1.0, Psi), I = 1 / D,
    {I * (B1 + M * A1), I * (B2 + M * A2), I * (B3 + M * A3), I * (B4 + M * A4),
     I * (B5 + M * A5), I * (B6 + M * A6), I * (B7 + M * A7), I * (B8 + M * A8)}.

%% bar(chi) psi = chi_L^+ psi_R + chi_R^+ psi_L
-spec dot(spinor(), spinor()) -> {float(), float()}.
dot({A1, B1, A2, B2, A3, B3, A4, B4}, {C1, D1, C2, D2, C3, D3, C4, D4}) ->
    {A1 * C3 + B1 * D3 + A2 * C4 + B2 * D4 + A3 * C1 + B3 * D1 + A4 * C2 + B4 * D2,
     A1 * D3 - B1 * C3 + A2 * D4 - B2 * C4 + A3 * D1 - B3 * C1 + A4 * D2 - B4 * C2}.

%% {--, -+, +-, ++} (electron, positron) of the squared amplitude summed over the polarisations, in units of e^6
-spec three({float(), float()}, {boson(), boson(), boson()}) -> {float(), float(), float(), float()}.
three({E, M} = El, {A, B, C}) ->
    P = math:sqrt(E * E - M * M), P1 = {E, 0.0, 0.0, P}, P2 = {E, 0.0, 0.0, -P},
    Us = [legs(P1, 1, M, u(El, H), A, B, C) || H <- [-1, 1]], Vs = [legs(P2, -1, M, v(El, H), A, B, C) || H <- [-1, 1]],
    [MM, MP, PM, PP] = [orders(U, V) || U <- Us, V <- Vs], {MM, MP, PM, PP}.

%% [ a leg's spinors after one boson, each with the other two bosons attached next ]
legs(P, Sign, M, Sp, A, B, C) -> {leg(P, Sign, M, Sp, A, B, C), leg(P, Sign, M, Sp, B, A, C), leg(P, Sign, M, Sp, C, A, B)}.

leg({E, _, _, Z}, Sign, M, Sp, {{K0, K1, K2, K3}, D1, D2, {GL, GR}, Es}, {_, _, _, {FL, FR}, Fs}, {_, _, _, {HL, HR}, Hs}) ->
    % the electron's propagator carries p1 - k, the positron's k - p2
    {Q, D} = case Sign of 1 -> {{E - K0, -K1, -K2, Z - K3}, D1}; -1 -> {{K0 - E, K1, K2, K3 - Z}, D2} end,
    [begin
         S = propagate(Q, M, D, slash(Ep, GL, GR, Sp)),
         case Sign of 1 -> {[slash(F, FL, FR, S) || F <- Fs], [slash(H, HL, HR, S) || H <- Hs]}; -1 -> S end
     end || Ep <- Es].

orders({UA, UB, UC}, {VA, VB, VC}) ->
    % the six orders: first boson from u, last from v, the middle one attached to u's spinor
    Zip = fun(F, I, J) -> element(J, lists:nth(I, F)) end,
    Ia = lists:seq(1, length(UA)), Ib = lists:seq(1, length(UB)), Ic = lists:seq(1, length(UC)),
    lists:sum([begin
                   {X1, Y1} = dot(lists:nth(C, VC), lists:nth(B, Zip(UA, A, 1))), {X2, Y2} = dot(lists:nth(B, VB), lists:nth(C, Zip(UA, A, 2))),
                   {X3, Y3} = dot(lists:nth(C, VC), lists:nth(A, Zip(UB, B, 1))), {X4, Y4} = dot(lists:nth(A, VA), lists:nth(C, Zip(UB, B, 2))),
                   {X5, Y5} = dot(lists:nth(B, VB), lists:nth(A, Zip(UC, C, 1))), {X6, Y6} = dot(lists:nth(A, VA), lists:nth(B, Zip(UC, C, 2))),
                   X = X1 + X2 + X3 + X4 + X5 + X6, Y = Y1 + Y2 + Y3 + Y4 + Y5 + Y6, X * X + Y * Y
               end || A <- Ia, B <- Ib, C <- Ic]).

%% a photon and a Z* whose polarisation vectors are those of the final Z (the factor of Z* -> H Z is the caller's), in e^4
-spec higgs_z({float(), float()}, boson(), boson()) -> {float(), float(), float(), float()}.
higgs_z({E, M} = El, {{K0, K1, K2, K3}, D1, D2, {GL, GR}, Es}, {_, _, _, {FL, FR}, Fs}) ->
    P = math:sqrt(E * E - M * M),
    Us = [begin U = u(El, H), {U, [propagate({E - K0, -K1, -K2, P - K3}, M, D1, slash(Ep, GL, GR, U)) || Ep <- Es]} end || H <- [-1, 1]],
    Vs = [begin V = v(El, H), {V, [propagate({K0 - E, K1, K2, K3 + P}, M, D2, slash(Ep, GL, GR, V)) || Ep <- Es]} end || H <- [-1, 1]],
    [MM, MP, PM, PP] =
        [lists:sum([begin
                        {X1, Y1} = dot(V, slash(F, FL, FR, S)), {X2, Y2} = dot(R, slash(F, FL, FR, U)),
                        X = X1 + X2, Y = Y1 + Y2, X * X + Y * Y
                    end || {S, R} <- lists:zip(Ss, Rs), F <- Fs]) || {U, Ss} <- Us, {V, Rs} <- Vs],
    {MM, MP, PM, PP}.
