%% QED corrections of order alpha to e- e+ -> gamma gamma, gamma Z and Z Z with polarised beams: the virtual photon on the
%% electron line, soft photons below omega, and pq_ee_hard's photons above it. The electron's mass is kept where it matters, in
%% the logarithms.
%%
%%   sigma_QED = sigma_Born + int d sigma_Born [ b (log(2 omega / sqrt s) + 3/4) + alpha / pi K(s, t) ] + sigma_hard(omega),
%%   b = 2 alpha / pi (log(s / me^2) - 1),   K = pi^2/3 - 1/2 + (V - V_DY) / 2,
%% V the finite part of the massless one-loop amplitude times the Born one over the Born one squared, alpha / (2 pi) in front,
%% and V_DY the same for e- e+ -> a neutral current: soft photons and the collinear logarithms do not depend on the final
%% state, so the difference of two processes is that of their massless virtual parts, and for the neutral current the massive
%% result is known (F. A. Berends, W. L. van Neerven and G. J. H. Burgers, Nucl. Phys. B 297, 429 (1988),
%% https://doi.org/10.1016/0550-3213(88)90313-6).
%%
%% V is derived in PQCF: the traces in d dimensions by pq_dirac, the reduction to bubbles, the three-mass triangle and
%% boxes by pq_ibp (comparison/ee/one_loop/interference.erl writes the coefficients to pq_ee_qed_table). They are evaluated
%% exactly at a rational point and expanded about d = 4 - 2 eps; the boxes are those of Z. Bern, L. J. Dixon and D. A. Kosower,
%% https://arxiv.org/abs/hep-ph/9306240. The poles in eps cancel in V - V_DY (poles/4, a test). For gamma gamma K is the known
%%   pi^2/3 + (1 - c^2)/(2 (1 + c^2)) [(1 + w/v + v/(2w)) log(w)^2 + (1 + 3v/(2w)) log w + (v <-> w)],  w = 1 - v = (1 - c)/2.
%% The left- and right-handed couplings factor out, so K is the same for both helicities. No weak corrections, no fermion loops.
-module(pq_ee_qed).
-export([total/4, delta/4, soft_virtual/3, k/4, poles/4, triangle/1]).

-type process() :: gamma_gamma | gamma_z | z_z.
-type estimate() :: {float(), float()}.
-export_type([process/0]).

-define(PI, 3.141592653589793).
-define(Q, 16777216).                                                    % s and t are rounded to 1/Q, in units of mz^2
-define(TOP, 7).                                                        % terms kept in eps

%% the cross section in pb, value and Monte Carlo error; options as pq_ee_hard's, omega 1e-4 sqrt(s)/2 by default
-spec total(process(), number(), {number(), number()}, map()) -> estimate().
total(Proc, E, Pol, Opts) -> {_, T, D} = parts(Proc, E, Pol, Opts), {T, D}.

%% the correction relative to the Born cross section, in per cent
-spec delta(process(), number(), {number(), number()}, map()) -> estimate().
delta(Proc, E, Pol, Opts) -> {B, T, D} = parts(Proc, E, Pol, Opts), {100 * (T / B - 1), 100 * D / B}.

parts(Proc, E, Pol, Opts0) ->
    Opts = maps:merge(#{omega => 1.0e-4 * E / 2, parameters => pq_ee_hard:parameters()}, Opts0),
    #{born := B, soft_virtual := V} = soft_virtual(Proc, E, Opts), {H, D} = pq_ee_hard:total(Proc, E, Pol, Opts),
    Born = pq_ee_born:polarised(B, Pol), {Born, Born + pq_ee_born:polarised(V, Pol) + H, D}.

%% the Born cross sections and what the virtual and soft photons add to them, by helicities, pb
-spec soft_virtual(process(), number(), map()) -> #{born := pq_ee_born:helicities(), soft_virtual := pq_ee_born:helicities()}.
soft_virtual(Proc, E, #{omega := W} = Opts) ->
    P = #{alpha := Al, me := Me, mz := Mz} = maps:get(parameters, Opts, pq_ee_hard:parameters()), S = float(E * E), Cm = maps:get(cos_max, Opts, 1.0),
    {M1, M2} = masses(Proc), Sq = S / (Mz * Mz), R = (M1 + M2) / Sq, J = math:sqrt((1 - R) * (1 - R) - 4 * M1 * M2 / (Sq * Sq)),
    % cos theta = tanh(y) / B flattens the poles; everything is even in y
    B = case Proc of z_z -> J / (1 - R); _ -> 1.0 end, Y = math:atanh(B * Cm), N = 64, H = Y / N,
    Lb = 2 * Al / ?PI * (2 * math:log(E / Me) - 1) * (math:log(2 * W / E) + 0.75), Q = maps:without([me], P),
    {Born, Corr} =
        lists:foldl(fun(I, {A1, A2}) ->
                            Th = math:tanh(I * H), C = Th / B, Wt = 2 * H / 3 * (1 - Th * Th) / B * (if I =:= 0; I =:= N -> 1; true -> 2 + 2 * (I rem 2) end),
                            D = pq_ee_born:distribution(Proc, S, C, Q), T = (M1 + M2 - Sq * (1 - J * C)) / 2,
                            F = Lb + Al / ?PI * k(Sq, T, M1, M2), {add(A1, D, Wt), add(A2, D, Wt * F)}
                    end, {#{}, #{}}, lists:seq(0, N)),
    #{born => Born, soft_virtual => Corr}.

add(A, D, W) -> maps:map(fun(K, V) -> maps:get(K, A, 0.0) + W * V end, D).

masses(gamma_gamma) -> {0, 0};
masses(gamma_z) -> {0, 1};
masses(z_z) -> {1, 1}.

%% K(s, t) for bosons of squared mass M1, M2 (0 or 1, in units of mz^2, as s and t)
-spec k(float(), float(), 0 | 1, 0 | 1) -> float().
k(S, T, M1, M2) -> ?PI * ?PI / 3 - 0.5 + lists:nth(3, expansion(S, T, M1, M2)) / 4.

%% the coefficients of 1/eps^2 and 1/eps that must vanish
-spec poles(float(), float(), 0 | 1, 0 | 1) -> {float(), float()}.
poles(S, T, M1, M2) -> [A, B | _] = expansion(S, T, M1, M2), {A, B}.

%% 2 Re(one loop x Born) / Born^2 minus the neutral current's 2 Re (-s)^-eps (-2/eps^2 - 3/eps - 8): [eps^-2, eps^-1, eps^0]
expansion(S0, T0, M1, M2) when M1 =< M2 ->
    S = round(S0 * ?Q), T = round(T0 * ?Q), U = (M1 + M2) * ?Q - S - T,
    S > 0 andalso T < 0 andalso U < 0 orelse error({pq_ee_qed, {not_physical, S0, T0}}),
    % the bosons in the other order: the same function at u, since charge conjugation exchanges their masses at fixed t
    {A, Born} = interference(S, T, M1, M2), {B, _} = interference(S, U, M1, M2),
    {-2, R} = times({-2, lists:zipwith(fun(X, Y) -> 2 * (X + Y) end, from(-2, A), from(-2, B))}, inverse(Born)),
    {-2, Dy} = times({-2, [-4.0, -6.0, -16.0]}, re_pow(math:log(S / ?Q), 1)),
    lists:zipwith(fun(X, Y) -> X - Y end, lists:sublist(R, 3), lists:sublist(Dy, 3)).

%% a series in eps is {Lowest power, Coefficients}
interference(S, T, M1, M2) ->
    [{born, N, D} | Rows] = pq_ee_qed_table:table(M1, M2), X = {S / ?Q, T / ?Q, M1, M2},
    {lists:foldl(fun({I, A, B}, Acc) -> plus(Acc, times(coefficient(A, B, S, T), master(I, X))) end, {-2, []}, Rows), coefficient(N, D, S, T)}.

%% numerator and denominator are exact integers, times the same power of Q, until the last division
coefficient(N, D, S, T) ->
    Deg = lists:max([B + C || {_, {_, B, C}} <- N ++ D]), P = fun(L) -> polynomial(L, S, T, Deg) end,
    {Low, Dn} = strip(0, P(D)), {Ln, Nm} = strip(0, P(N)), [D0 | _] = Dn,
    times({Ln, [ratio(X, D0) || X <- Nm]}, inverse({Low, [ratio(X, D0) || X <- Dn]})).

ratio(A, B) -> Sh = 1 bsl 200, (A * Sh div B) / Sh.

strip(K, [0 | L]) -> strip(K + 1, L);
strip(K, L) -> {K, L}.

polynomial(L, S, T, Deg) ->
    Byd = lists:foldl(fun({C, {A, B, G}}, M) ->
                              maps:update_with(A, fun(V) -> V + C * ipow(S, B) * ipow(T, G) * ipow(?Q, Deg - B - G) end,
                                               C * ipow(S, B) * ipow(T, G) * ipow(?Q, Deg - B - G), M)
                      end, #{}, L),
    % d^A = (4 - 2 eps)^A
    [lists:sum([V * binomial(A, K) * ipow(4, A - K) * ipow(-2, K) || {A, V} <- maps:to_list(Byd), K =< A])
     || K <- lists:seq(0, lists:max(maps:keys(Byd)))].

ipow(_, 0) -> 1;
ipow(X, N) -> X * ipow(X, N - 1).

binomial(_, 0) -> 1;
binomial(N, K) -> binomial(N, K - 1) * (N - K + 1) div K.

%% the real parts of the master integrals, r_Gamma / (16 pi^2) and the scale mu = mz removed; X = {s, t, m1^2, m2^2}
master({1, 0, 1, 0}, {_, T, _, _}) -> bubble(T);
master({0, 1, 0, 1}, {S, _, _, _}) -> bubble(S);
master({0, 1, 1, 0}, {_, _, 1, _}) -> bubble(1.0);
master({0, 0, 1, 1}, {_, _, _, 1}) -> bubble(1.0);
master({0, 1, 1, 1}, {S, _, 1, 1}) -> {0, [triangle(S)]};
master({1, 1, 1, 1}, {S, T, M1, M2}) ->
    Ls = math:log(S), Lt = math:log(-T), Sq = (Ls - Lt) * (Ls - Lt) - ?PI * ?PI, Two = fun(P) -> times({-2, [2.0]}, P) end,
    St = plus(Two(re_pow(Ls, 1)), Two(re_pow(Lt, 0))), Mass = times({-2, [-2.0]}, re_pow(0.0, 1)),
    {Poles, Fin} =
        case {M1, M2} of
            {0, 0} -> {St, -Sq - ?PI * ?PI};
            {0, 1} -> {plus(St, Mass), -2 * li2(1 - 1 / S) - 2 * li2(1 - 1 / T) - Sq - ?PI * ?PI / 3};
            {1, 1} -> {plus(plus(St, plus(Mass, Mass)), times({-2, [1.0]}, re_pow(-Ls, 1))), -4 * li2(1 - 1 / T) - Sq}
        end,
    times({0, [1 / (S * T)]}, {-2, lists:sublist(element(2, plus(Poles, {0, [Fin]})), 3)}).

%% (-x - i0)^-eps / (eps (1 - 2 eps))
bubble(X) -> times({-1, [math:pow(2, K) || K <- lists:seq(0, ?TOP)]}, re_pow(math:log(abs(X)), if X > 0 -> 1; true -> 0 end)).

%% the triangle with three massive legs s, 1, 1 (s > 4): N. I. Usyukina and A. I. Davydychev, Phys. Lett. B 298, 363 (1993),
%% https://doi.org/10.1016/0370-2693(93)91834-A, at two equal masses; -int_0^1 dx log(x (1 - x) s) / (1 - x (1 - x) s)
-spec triangle(float()) -> float().
triangle(S) when S > 4 ->
    X = 1 / S, La = math:sqrt(1 - 4 * X), R = 2 * X / (1 - 2 * X + La), L = math:log(R),
    (4 * li2(-R) + L * L + ?PI * ?PI / 3) / (La * S).

%% Re exp(-eps (L - i N pi))
re_pow(L, N) ->
    {_, _, Cs} = lists:foldl(fun(K, {Re, Im, A}) ->
                                     % (Re + i Im) (-(L - i N pi)) / K
                                     W = N * ?PI, {(-Re * L - Im * W) / K, (Re * W - Im * L) / K, [Re | A]}
                             end, {1.0, 0.0, []}, lists:seq(1, ?TOP + 1)),
    {0, lists:reverse(Cs)}.

%% Re Li_2
li2(X) when X > 1 -> L = math:log(X), ?PI * ?PI / 3 - L * L / 2 - li2(1 / X);
li2(X) when X < -1 -> L = math:log(-X), -?PI * ?PI / 6 - L * L / 2 - li2(1 / X);
li2(X) when X == 1 -> ?PI * ?PI / 6;
li2(X) when X > 0.5 -> ?PI * ?PI / 6 - math:log(X) * math:log(1 - X) - li2(1 - X);
li2(X) when X < -0.5 -> L = math:log(1 - X), -L * L / 2 - li2(X / (X - 1));
li2(X) -> lists:foldl(fun(K, A) -> X * A + 1 / (K * K) end, 0.0, lists:seq(60, 1, -1)) * X.

from(L, {L, C}) -> C ++ lists:duplicate(max(0, 3 - length(C)), 0.0);
from(L, {K, C}) when K > L -> from(L, {K - 1, [0.0 | C]}).

plus({K, A}, {L, B}) when K > L -> plus({L, B}, {K, A});
plus({K, A}, {L, B}) -> {K, add_lists(A, lists:duplicate(L - K, 0.0) ++ B)}.

add_lists([X | A], [Y | B]) -> [X + Y | add_lists(A, B)];
add_lists([], B) -> B;
add_lists(A, []) -> A.

times({K, A}, {L, B}) ->
    {K + L, lists:sublist(lists:foldr(fun(X, Acc) -> add_lists([X * Y || Y <- B], [0.0 | Acc]) end, [], A), ?TOP + 1)}.

%% 1 / series; the lowest coefficient is not zero
inverse({K, [A | Rest]}) ->
    {-K, lists:reverse(lists:foldl(fun(_, Rev) -> [-dot(Rest, Rev) / A | Rev] end, [1 / A], lists:seq(1, ?TOP)))}.

dot([X | A], [Y | B]) -> X * Y + dot(A, B);
dot(_, _) -> 0.0.
