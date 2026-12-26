%% Weak corrections of order alpha to e- e+ -> gamma gamma with polarised beams, in the on-shell scheme with alpha(0): the virtual
%% Z and W, without the virtual photon (pq_ee_qed). The electron is massless.
%%
%%   delta_L = alpha / (4 pi) (gL^2 V_Z + V_W / (2 sw^2)),   delta_R = alpha / (4 pi) gR^2 V_Z
%% relative to the Born cross section for a left- and a right-handed electron, V = 2 Re(one loop x Born) / Born^2,
%% gL = (-1/2 + sw^2)/(sw cw), gR = sw/cw.
%%
%%   Z: the diagrams of the virtual photon with a massive boson. W: the photons couple to the W, with a would-be Goldstone line
%% between them and the contact term (Feynman gauge). Both are derived in PQCF: traces in d dimensions, reduction to master
%% integrals (comparison/ee/one_loop/weak.erl writes the coefficients to pq_ee_weak_table).
%%   Added here: the electron's wave function, -(d - 2)^2/d A0 for each boson, and the renormalisation of the photon's coupling.
%% With alpha(0) all fermion loops cancel in the latter and the photon-Z mixing leaves -2 B0(0; mW, mW) for each photon on a
%% left-handed electron, nothing on a right-handed one. s-channel diagrams vanish: a system of spin 1 does not decay to two
%% photons (Landau and Yang), and the Higgs boson does not couple to a massless electron.
%%   The poles in d - 4 cancel in V_Z and V_W separately (poles/3, a test).
%%
%% The master integrals in units of the boson's mass, real parts: the box with a massive boson and three massless lines is box 8
%% of R. K. Ellis and G. Zanderighi, https://arxiv.org/abs/0712.1851. The box with a neutrino and three W is, from its Feynman
%% parameters with y = 2/sqrt(s) sin x below y^2 s = 4 and 2/sqrt(s) cosh x above, r = 2 t/sqrt(s),
%%   D0 = 4/s [int_0^(pi/2) x dx / (1 - t + r sin x) - int_0^(arcosh(sqrt(s)/2)) x dx / (1 - t + r cosh x)]   (s > 4),
%% the second integral in dilogarithms.
-module(pq_ee_weak).
-export([delta/3, delta/4, helicity_deltas/2, parts/2, v/3, poles/3, box/2, cosh_integral/3]).

-import(pq_eps, [coefficient/4, re_pow/2, li2/1, from/2, plus/2, times/2, inverse/1]).

-define(PI, 3.141592653589793).
-define(Q, 16777216).                                                   % s and t are rounded to 1/Q, in units of the boson's mass squared
-define(ZETA3, 1.2020569031595942).

%% the correction in per cent of the Born cross section; options: cos_max (|cos theta| < cos_max < 1, default 0.9), parameters
-spec delta(gamma_gamma | gamma_z | z_z | higgs_z, number(), {number(), number()}) -> float().
delta(Proc, E, Pol) -> delta(Proc, E, Pol, #{}).

%% gamma_z, z_z, higgs_z: pq_ee_weak_gz, pq_ee_weak_zz and pq_ee_weak_zh, with their options
-spec delta(gamma_gamma | gamma_z | z_z | higgs_z, number(), {number(), number()}, map()) -> float().
delta(gamma_z, E, Pol, Opts) -> pq_ee_weak_gz:delta(gamma_z, E, Pol, Opts);
delta(z_z, E, Pol, Opts) -> pq_ee_weak_zz:delta(z_z, E, Pol, Opts);
delta(higgs_z, E, Pol, Opts) -> pq_ee_weak_zh:delta(higgs_z, E, Pol, Opts);
delta(gamma_gamma, E, {P1, P2}, Opts) when abs(P1) =< 1, abs(P2) =< 1, P1 * P2 < 1 ->
    #{'-+' := Dl, '+-' := Dr} = helicity_deltas(E, Opts), L = (1 - P1) * (1 + P2), R = (1 + P1) * (1 - P2),
    (L * Dl + R * Dr) / (L + R).

%% for an electron of helicity - or + (and a positron of the other one), per cent
-spec helicity_deltas(number(), map()) -> #{'-+' := float(), '+-' := float()}.
helicity_deltas(E, Opts) -> #{z := {Zl, Zr}, w := W} = parts(E, Opts), #{'-+' => Zl + W, '+-' => Zr}.

%% the virtual Z's part for the two helicities and the virtual W's, per cent
-spec parts(number(), map()) -> #{z := {float(), float()}, w := float()}.
parts(E, Opts) ->
    #{alpha := Al, mw := Mw, mz := Mz} = P = maps:get(parameters, Opts, pq_ee_born:parameters()), C = maps:get(cos_max, Opts, 0.9),
    C > 0 andalso C < 1 orelse error({pq_ee_weak, {cos_max, C}}),
    {Gl, Gr, Sw2} = pq_ee_born:couplings(P), S = float(E * E), K = 100 * Al / (4 * ?PI),
    % cos theta = tanh y: the Born cross section becomes 1 + cos^2 theta; everything is even in y
    N = 32, Y = math:atanh(C),
    {B, Z, W} =
        lists:foldl(fun(I, {A0, A1, A2}) ->
                            X = math:tanh(I * Y / N), T = -S * (1 - X) / 2, F = (1 + X * X) * (if I =:= 0; I =:= N -> 1; true -> 2 + 2 * (I rem 2) end),
                            {A0 + F, A1 + F * v(z, S / (Mz * Mz), T / (Mz * Mz)), A2 + F * v(w, S / (Mw * Mw), T / (Mw * Mw))}
                    end, {0, 0, 0}, lists:seq(0, N)),
    #{z => {K * Gl * Gl * Z / B, K * Gr * Gr * Z / B}, w => K * W / B / (2 * Sw2)}.

%% V_Z and V_W at s and t in units of the boson's mass squared
-spec v(z | w, float(), float()) -> float().
v(B, S, T) -> lists:nth(3, expansion(B, S, T)).

%% the coefficients of 1/eps^2 and 1/eps that must vanish
-spec poles(z | w, float(), float()) -> {float(), float()}.
poles(B, S, T) -> [P2, P1 | _] = expansion(B, S, T), {P2, P1}.

expansion(B, S0, T0) ->
    S = round(S0 * ?Q), T = round(T0 * ?Q), U = -S - T,
    S > 0 andalso T < 0 andalso U < 0 orelse error({pq_ee_weak, {not_physical, S0, T0}}),
    [{born, N, D} | Rows] = pq_ee_weak_table:table(B),
    % the photons in the other order: the same function at u
    F = fun(X) -> lists:foldl(fun({I, A, C}, Acc) -> plus(Acc, times(coefficient(A, C, [S, X], ?Q), master(B, I, S / ?Q, X / ?Q))) end, {-2, []}, Rows) end,
    Loops = times(plus(F(T), F(U)), inverse(coefficient(N, D, [S, T], ?Q))),
    Wave = times(times({0, [-4.0, 8.0, -4.0]}, inverse({0, [4.0, -2.0]})), tadpole()),
    Mixing = case B of z -> {0, [0.0]}; w -> times({0, [-4.0]}, times(gamma_ratio(), {-1, [1.0]})) end,
    lists:sublist(from(-2, times({0, [2.0]}, plus(Loops, plus(Wave, Mixing)))), 3).

%% Gamma(1 + eps) / r_Gamma, r_Gamma = Gamma(1 - eps)^2 Gamma(1 + eps) / Gamma(1 - 2 eps) taken out of every integral
gamma_ratio() -> {0, [1.0, 0.0, ?PI * ?PI / 6, 2 * ?ZETA3]}.

tadpole() -> times(gamma_ratio(), {-1, [1.0, 1.0, 1.0, 1.0]}).

master(z, {1, 0, 0, 0}, _, _) -> tadpole();
master(w, {0, 1, 0, 0}, _, _) -> tadpole();
master(_, {1, 0, 1, 0}, _, T) -> bubble_t(T);
master(z, {0, 1, 0, 1}, S, _) -> times({-1, [math:pow(2, K) || K <- lists:seq(0, 7)]}, re_pow(math:log(S), 1));
master(z, {1, 1, 0, 1}, S, _) -> {0, [(?PI * ?PI / 6 - li2(1 + S)) / S]};
master(z, {1, 1, 1, 1}, S, T) ->
    L = math:log(S), L1 = math:log(1 - T),
    times({0, [1 / (S * (T - 1))]}, {-2, [1.0, -L - 2 * L1, -4 * li2(T / (T - 1)) - li2(1 + 1 / S) - ?PI * ?PI / 6 + 2 * L * L1]});
master(w, {0, 1, 0, 1}, S, _) when S > 4 -> {-1, [1.0, 2 - math:sqrt(1 - 4 / S) * 2 * math:acosh(math:sqrt(S) / 2)]};
master(w, {0, 1, 0, 1}, S, _) -> {-1, [1.0, 2 - math:sqrt(4 / S - 1) * 2 * math:asin(math:sqrt(S) / 2)]};
master(w, {1, 1, 1, 0}, _, T) -> {0, [-li2(T) / T]};
master(w, {1, 1, 0, 1}, S, _) -> {0, [2 * triangle(S)]};
master(w, {0, 1, 1, 1}, S, _) -> {0, [triangle(S)]};
master(w, {1, 1, 1, 1}, S, T) -> {0, [box(S, T)]}.

%% one massless and one massive line, t < 0, to the order eps
bubble_t(T) ->
    A = 1 - T, L = math:log(A), X = 2 + A / T * (L + li2(-T / A)), Sq = (2 - A * (L * L - 2 * L + 2)) / T,
    times(gamma_ratio(), {-1, [1.0, 2 + A / T * L, 1 + Sq / 2 + X]}).

%% three W and the legs 0, 0, s; with a neutrino opposite to s it is twice this
triangle(S) when S > 4 -> A = 2 * math:acosh(math:sqrt(S) / 2), (A * A - ?PI * ?PI) / (2 * S);
triangle(S) -> A = 2 * math:asin(math:sqrt(S) / 2), -A * A / (2 * S).

%% the real part of the box with a neutrino and three W
-spec box(float(), float()) -> float().
box(S, T) ->
    R = 2 * T / math:sqrt(S), A = 1 - T, H = math:sqrt(S) / 2, Sin = fun(X) -> X / (A + R * math:sin(X)) end,
    4 / S * if S > 4 -> simpson(Sin, ?PI / 2) - cosh_integral(A, R, math:acosh(H)); true -> simpson(Sin, math:asin(H)) end.

%% int_0^P x dx / (a + r cosh x), a > -r > 0: with z = exp x the denominator has the roots rho and 1/rho, z < rho; the integrand
%% is too steep at P for a rule with fixed steps when s and -t are large
-spec cosh_integral(float(), float(), float()) -> float().
cosh_integral(A, R, P) ->
    Q = math:sqrt((A - R) * (A + R)), Rho = (A + Q) / -R, Z = math:exp(P),
    F = fun(X) -> P * math:log(abs(1 - Z / X)) + li2(Z / X) - li2(1 / X) end,
    (F(1 / Rho) - F(Rho)) / Q.

simpson(F, B) ->
    N = 200, H = B / N,
    H / 3 * lists:sum([(if J =:= 0; J =:= N -> 1; true -> 2 + 2 * (J rem 2) end) * F(J * H) || J <- lists:seq(0, N)]).
