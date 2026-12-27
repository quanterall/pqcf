%% Four charged leptons and a photon at tree level with massive leptons: the squared helicity amplitudes of
%% e- e+ -> f- f+ gamma, e- e+ -> e- e+ gamma and e- e- -> e- e- gamma used by pq_ee_hard.
%%
%% Every diagram is a photon or Z between two lepton lines, one of which emits the real photon. With the chiral currents
%% J_a^mu = psibar gamma^mu P_a psi' (a = L, R) an exchange is sum_ab G_ab(q^2) J_a . J'_b, G_ab = 1/q^2 + g_a g_b / (q^2 - mz^2).
%% The term q q / mz^2 of the Z propagator is dropped: it is of the order (lepton mass / mz)^2.
-module(pq_ee_four).
-export([squared/3, spinor/4, current/2]).
-import(pq_ee_line, [slash/4]).

-type lepton() :: {pq_ee_line:vec(), float(), float()}.                % momentum, mass, p.k
%% {--, -+, +-, ++} of the first two leptons' helicities, summed over the final ones and the photon's polarisations, in e^6
-spec squared(pair | bhabha | moller, {lepton(), lepton(), lepton(), lepton(), {pq_ee_line:vec(), [pq_ee_line:vec()]}}, map()) ->
          {float(), float(), float(), float()}.
squared(moller, {P1, P2, P3, P4, K}, G) ->
    % both electrons in, both out: the two assignments of the final electrons with opposite signs
    A = line(in, P1, out, P3, K), B = line(in, P2, out, P4, K), C = line(in, P1, out, P4, K), D = line(in, P2, out, P3, K),
    G13 = g(q2(P1, P3), G), G24 = g(q2(P2, P4), G), G14 = g(q2(P1, P4), G), G23 = g(q2(P2, P3), G),
    sum(fun(H1, H2, H3, H4, E) ->
                sub(add(ex(e(A, H1, H3, E), n(B, H2, H4), G24), ex(n(A, H1, H3), e(B, H2, H4, E), G13)),
                    add(ex(e(C, H1, H4, E), n(D, H2, H3), G23), ex(n(C, H1, H4), e(D, H2, H3, E), G14)))
        end);
squared(exchange, {P1, P2, P3, P4, K}, G) ->
    A = line(in, P1, out, P3, K), B = line(in, P2, out, P4, K), G13 = g(q2(P1, P3), G), G24 = g(q2(P2, P4), G),
    sum(fun(H1, H2, H3, H4, E) -> add(ex(e(A, H1, H3, E), n(B, H2, H4), G24), ex(n(A, H1, H3), e(B, H2, H4, E), G13)) end);
squared(anti_exchange, {P1, P2, P3, P4, K}, G) ->
    A = line(in, P1, out, P3, K), B = line(anti_out, P4, anti_in, P2, K), G13 = g(q2(P1, P3), G), G24 = g(q2(P2, P4), G),
    sum(fun(H1, H2, H3, H4, E) -> add(ex(e(A, H1, H3, E), n(B, H4, H2), G24), ex(n(A, H1, H3), e(B, H4, H2, E), G13)) end);
squared(Proc, {P1, P2, P3, P4, K}, G) ->
    A = line(in, P1, anti_in, P2, K), B = line(anti_out, P4, out, P3, K),
    Gi = g(s2(P3, P4), G), Gf = g(s2(P1, P2), G),
    S = fun(H1, H2, H3, H4, E) -> add(ex(e(A, H1, H2, E), n(B, H4, H3), Gi), ex(n(A, H1, H2), e(B, H4, H3, E), Gf)) end,
    case Proc of
        pair -> sum(S);
        bhabha ->
            C = line(in, P1, out, P3, K), D = line(anti_out, P4, anti_in, P2, K), G24 = g(q2(P2, P4), G), G13 = g(q2(P1, P3), G),
            sum(fun(H1, H2, H3, H4, E) ->
                        sub(S(H1, H2, H3, H4, E), add(ex(e(C, H1, H3, E), n(D, H4, H2), G24), ex(n(C, H1, H3), e(D, H4, H2, E), G13)))
                end)
    end.

sum(F) ->
    [MM, MP, PM, PP] = [lists:sum([begin {X, Y} = F(H1, H2, H3, H4, E), X * X + Y * Y end || H3 <- [1, 2], H4 <- [1, 2], E <- [1, 2]])
                        || H1 <- [1, 2], H2 <- [1, 2]],
    {MM, MP, PM, PP}.

e({_, Em}, I, J, E) -> element(E, element(J, element(I, Em))).
n({No, _}, I, J) -> element(J, element(I, No)).

%% G_ab with the width where q^2 > 0; {LL, LR, RR}
g(Q, #{couplings := {L, R}, mz := M, gz := W}) ->
    D = Q - M * M, B = if Q > 0 -> M * W; true -> 0.0 end, N = D * D + B * B, X = D / N, Y = -B / N, I = 1 / Q,
    {{I + L * L * X, L * L * Y}, {I + L * R * X, L * R * Y}, {I + R * R * X, R * R * Y}}.

s2({{A, B, C, D}, _, _}, {{A1, B1, C1, D1}, _, _}) -> sq(A + A1) - sq(B + B1) - sq(C + C1) - sq(D + D1).
q2({{A, B, C, D}, _, _}, {{A1, B1, C1, D1}, _, _}) -> sq(A - A1) - sq(B - B1) - sq(C - C1) - sq(D - D1).
sq(X) -> X * X.

%% the line from the spinor psi (u of an incoming, v of an outgoing antiparticle) to psibar: currents by helicities, without and with
%% the photon. The electron's charge -1 at each vertex; the overall sign of all diagrams is common.
line(T1, {P1, M, D1}, T2, {P2, _, D2}, {K, Es}) ->
    % momentum along the arrow after / before the emission
    S1 = case T1 of in -> -1.0; anti_out -> 1.0 end, S2 = case T2 of out -> 1.0; anti_in -> -1.0 end,
    % psi carries -S1 p1: (−S1 p1 − k)^2 − m^2 = 2 S1 p1.k; psibar carries S2 p2: (S2 p2 + k)^2 - m^2 = 2 S2 p2.k
    Qa = comb(-S1, P1, -1.0, K), Da = 2 * S1 * D1, Qb = comb(S2, P2, 1.0, K), Db = 2 * S2 * D2,
    As = [spinor(T1, P1, M, H) || H <- [-1, 1]], Bs = [spinor(T2, P2, M, H) || H <- [-1, 1]],
    Ae = [[prop(Qa, M, Da, slash(E, 1.0, 1.0, A)) || E <- Es] || A <- As],
    Be = [[prop(Qb, M, Db, slash(E, 1.0, 1.0, B)) || E <- Es] || B <- Bs],
    {list_to_tuple([list_to_tuple([current(B, A) || B <- Bs]) || A <- As]),
     list_to_tuple([list_to_tuple([list_to_tuple([cadd(current(B, Ax), current(Bx, A)) || {Ax, Bx} <- lists:zip(Ax2, Bx2)])
                                   || {B, Bx2} <- lists:zip(Bs, Be)]) || {A, Ax2} <- lists:zip(As, Ae)])}.

comb(A, {T, X, Y, Z}, B, {T1, X1, Y1, Z1}) -> {A * T + B * T1, A * X + B * X1, A * Y + B * Y1, A * Z + B * Z1}.

prop(Q, M, D, {A1, A2, A3, A4, A5, A6, A7, A8} = Psi) ->
    {B1, B2, B3, B4, B5, B6, B7, B8} = slash(Q, 1.0, 1.0, Psi), I = 1 / D,
    {I * (B1 + M * A1), I * (B2 + M * A2), I * (B3 + M * A3), I * (B4 + M * A4),
     I * (B5 + M * A5), I * (B6 + M * A6), I * (B7 + M * A7), I * (B8 + M * A8)}.

%% u or v of the momentum P with helicity H
spinor(T, {E, X, Y, Z}, M, H) ->
    P = math:sqrt(X * X + Y * Y + Z * Z), A = math:sqrt(E + P), B = M / A, U = T =:= in orelse T =:= out,
    S = case U of true -> H; false -> -H end,
    Pt = math:sqrt(X * X + Y * Y), {Cp, Sp} = if Pt > 0 -> {X / Pt, Y / Pt}; true -> {1.0, 0.0} end,
    {Ch, Sh} = if Z >= 0 -> C = math:sqrt((P + Z) / (2 * P)), {C, Pt / (2 * P * C)}; true -> C = math:sqrt((P - Z) / (2 * P)), {Pt / (2 * P * C), C} end,
    {X1, Y1, X2, Y2} = case S of 1 -> {Ch, 0.0, Sh * Cp, Sh * Sp}; -1 -> {-Sh * Cp, Sh * Sp, Ch, 0.0} end,
    % u: L sqrt(E - H p), R sqrt(E + H p); v: L sqrt(E + H p), R -sqrt(E - H p)
    {L, R} = case {U, H} of {true, 1} -> {B, A}; {true, -1} -> {A, B}; {false, 1} -> {A, -B}; {false, -1} -> {B, -A} end,
    {L * X1, L * Y1, L * X2, L * Y2, R * X1, R * Y1, R * X2, R * Y2}.

%% {J_L, J_R}, each {t, x, y, z} complex: J_L = chi_L^+ sigmabar psi_L, J_R = chi_R^+ sigma psi_R, sigma = (1, s), sigmabar = (1, -s)
current({A1, B1, A2, B2, A3, B3, A4, B4}, {C1, D1, C2, D2, C3, D3, C4, D4}) ->
    {pauli(-1.0, A1, B1, A2, B2, C1, D1, C2, D2), pauli(1.0, A3, B3, A4, B4, C3, D3, C4, D4)}.

pauli(S, A1, B1, A2, B2, C1, D1, C2, D2) ->
    % conj(a_i) c_j
    X11 = A1 * C1 + B1 * D1, Y11 = A1 * D1 - B1 * C1, X22 = A2 * C2 + B2 * D2, Y22 = A2 * D2 - B2 * C2,
    X12 = A1 * C2 + B1 * D2, Y12 = A1 * D2 - B1 * C2, X21 = A2 * C1 + B2 * D1, Y21 = A2 * D1 - B2 * C1,
    {X11 + X22, Y11 + Y22, S * (X12 + X21), S * (Y12 + Y21), S * (Y12 - Y21), S * (X21 - X12), S * (X11 - X22), S * (Y11 - Y22)}.

cadd({A, B}, {C, D}) -> {add8(A, C), add8(B, D)}.
add8({A1, A2, A3, A4, A5, A6, A7, A8}, {B1, B2, B3, B4, B5, B6, B7, B8}) ->
    {A1 + B1, A2 + B2, A3 + B3, A4 + B4, A5 + B5, A6 + B6, A7 + B7, A8 + B8}.

ex({L1, R1}, {L2, R2}, {{A, B}, {C, D}, {E, F}}) ->
    {X1, Y1} = mink(L1, L2), {X2, Y2} = mink(L1, R2), {X3, Y3} = mink(R1, L2), {X4, Y4} = mink(R1, R2),
    U = X2 + X3, V = Y2 + Y3,
    {A * X1 - B * Y1 + C * U - D * V + E * X4 - F * Y4, A * Y1 + B * X1 + C * V + D * U + E * Y4 + F * X4}.
mink({A1, B1, A2, B2, A3, B3, A4, B4}, {C1, D1, C2, D2, C3, D3, C4, D4}) ->
    {A1 * C1 - B1 * D1 - A2 * C2 + B2 * D2 - A3 * C3 + B3 * D3 - A4 * C4 + B4 * D4,
     A1 * D1 + B1 * C1 - A2 * D2 - B2 * C2 - A3 * D3 - B3 * C3 - A4 * D4 - B4 * C4}.
add({A, B}, {C, D}) -> {A + C, B + D}.
sub({A, B}, {C, D}) -> {A - C, B - D}.
