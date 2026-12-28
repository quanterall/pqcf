#!/usr/bin/env escript
%% First-order QCD corrections to decays of W, Z, Higgs bosons and top quarks and to the Drell-Yan processes, https://arxiv.org/abs/hep-ph/0610268
%%   rebar3 compile && escript comparison/sanc/qcd.escript [Part]
%% Part: decays, higgs, top, printed, drell_yan or all (default). Only top needs the Rust library. Input: alpha_s = 0.107; the paper prints none, see decays and top.
-define(AS, 0.107).
main(Args) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), "sanc"), [binary]), {module, M} = code:load_binary(M, "", Bin),
    Part = case Args of [P | _] -> P; [] -> "all" end, All = ["decays", "higgs", "top", "printed", "drell_yan"],
    lists:member(Part, ["all" | All]) orelse begin io:format("parts: ~ts~n", [lists:join(", ", All)]), halt(1) end,
    [part(X) || X <- All, Part =:= "all" orelse Part =:= X].

f(X, D) -> [case X < 0 of true -> "−"; false -> "" end, sanc:f(abs(X), D)].
unit() -> ?AS * 4 / 3 / math:pi().
mw() -> 80.425.
mz() -> 91.1876.
sw2() -> 1 - mw() * mw() / mz() / mz().

part("decays") ->
    V = fun(I, Q) -> X = I - 2 * Q * sw2(), [{v, X * X}, {a, I * I}] end,
    D = fun(C, M, A, B) -> 100 * pq_qcd_pair:delta(C, #{mass => M, m1 => A, m2 => B, alpha_s => ?AS}) end,
    sanc:table("Decays into two quarks, correction in per cent", ["decay", "paper", "PQCF", "PQCF, only the vector current", "PQCF, only the axial current"],
        [[T, P, f(D(C, M, A, B), 3), f(D([{v, 1}], M, A, B), 3), f(D([{a, 1}], M, A, B), 3)]
         || {T, P, C, M, A, B} <- [{"W → c anti-s", "3.44", [{v, 1}, {a, 1}], mw(), 1.5, 0.15}, {"Z → b anti-b", "3.88", V(-0.5, -1 / 3), mz(), 4.7, 4.7}, {"Z → u anti-u", "3.41", V(0.5, 2 / 3), mz(), 0.062, 0.062}]]),
    io:format("~nMassless quarks, αs/π: ~ts %~n", [f(100 * ?AS / math:pi(), 3)]);
part("higgs") ->
    sanc:table("H → q anti-q for a Higgs mass of 120 GeV, in units of CF αs/π", ["quark mass, GeV", "PQCF", "printed limit", "difference"],
        [[io_lib:format("~p", [M]), f(X, 4), f(L, 4), f(X - L, 4)] || M <- [0.01, 0.1, 1.5, 4.7], X <- [pq_qcd_pair:delta([{s, 1}], #{mass => 120.0, m1 => M, m2 => M, alpha_s => ?AS}) / unit()], L <- [2.25 + 3 * math:log(M / 120)]]);
part("top") ->
    G = 1 / 137.03599911 / sw2(), W2 = mw() * mw(), Tw = 178.0, Bw = 4.7,
    B = G / (16 * W2 * Tw * Tw * Tw) * kal(W2, Tw * Tw, Bw * Bw) * (math:pow(Tw * Tw - Bw * Bw, 2) + W2 * (Tw * Tw + Bw * Bw) - 2 * W2 * W2), E = G * mw() / 12, Gw = 1.5930 * 0.22018 / 0.16405,
    D = unit() * pq_qcd_pair:top(Tw, Bw, mw()), #{delta := {C, Dc}} = pq_top_gluon:width(#{mt => Tw, mb => Bw, mw => mw(), mz => mz(), gw => Gw, alpha_s => ?AS, m1 => 0.0, m2 => 0.0, points => 3000000}),
    sanc:table("Top quark, mt = 178 GeV", ["quantity", "paper", "PQCF"],
        [["Γ(t → b W), lowest order, GeV", "1.5930", f(B, 4)], ["Γ(W → e ν), GeV", "0.22018", f(E, 5)], ["Γ(t → b e ν) as a product, GeV", "0.16405", f(B * E / Gw, 5)],
         ["correction of t → b W, %", "−7.32", f(100 * D, 2)], ["correction of t → b e ν, %", "−8.48", ["−", sanc:e(-100 * C, 100 * Dc, 3)]], ["Γ(t → b W), one loop, GeV", "1.4764", f(B * (1 + D), 4)]]),
    io:format("~nWidth of the W from the three widths of the paper: ~ts GeV~n", [f(Gw, 3)]);
part("printed") ->
    [V, X, H] = printed(178.0, 4.7, mw() * mw(), 1.0e-3), T = pq_qcd_pair:top(178.0, 4.7, mw()),
    sanc:table("t → b W from the printed formulas, per cent", ["part", "value"],
        [["virtual and soft, proportional to the lowest order", f(100 * unit() * V, 3)], ["the additional term", f(100 * unit() * X, 3)], ["hard", f(100 * unit() * H, 3)], ["sum", f(100 * unit() * (V + X + H), 2)],
         ["PQCF", f(100 * unit() * T, 2)], ["paper", "−7.32"]]),
    sanc:table("Missing term for a massless b quark, in units of CF αs/π", ["MW²/mt²", "PQCF − printed", "(1 − x) ln(1 − x) / (2 x (1 + 2 x))"],
        [begin
             Mb = 1.0e-5, S = Y, [V1, _, H1] = printed(1.0, Mb, S, 1.0e-7), {L0, La} = {lg(kal(S, 1.0, Mb * Mb) / (1 + Mb * Mb - S)), kal(S, 1.0, Mb * Mb)},
             [f(Y, 2), f(pq_qcd_pair:top(1.0, Mb, math:sqrt(S)) - V1 - H1 - Mb * L0 / La / 2, 4), f((1 - Y) * math:log(1 - Y) / (2 * Y * (1 + 2 * Y)), 4)]
         end || Y <- [0.05, 0.1, 0.2041, 0.3, 0.45]]);
part("drell_yan") ->
    P2 = math:pi() * math:pi(),
    sanc:table("Drell-Yan, virtual and soft gluons in units of CF αs/π", ["process", "√s, GeV", "quark masses, GeV", "largest gluon energy, GeV", "PQCF", "printed", "difference / π²"],
        [begin
             S = Q * Q, L = math:log(S / A / B), {V, So, _} = pq_qcd_pair:parts(v, S, A, B, E, 24), Pr = math:log(4 * E * E / S) * (L - 1) + 1.5 * L - 2 - P2 / 6,
             [N, io_lib:format("~p", [Q]), [io_lib:format("~p", [A]), ", ", io_lib:format("~p", [B])], io_lib:format("~p", [E]), f(V + So, 4), f(Pr, 4), f((V + So - Pr) / P2, 5)]
         end || {N, Q, A, B} <- [{"neutral", 91.1876, 0.062, 0.062}, {"neutral", 500.0, 0.1, 0.1}, {"charged", 80.425, 0.062, 0.083}, {"charged", 200.0, 0.01, 0.1}], E <- [0.01, 0.001]]),
    io:format("~nThe difference π²/2 in per cent of the lowest order: ~ts~n", [f(100 * unit() * P2 / 2, 1)]).

kal(S, A, B) -> D = S - A - B, math:sqrt(max(0.0, D * D - 4 * A * B)).
lg(X) -> math:log((1 + X) / (1 - X)).

%% the printed virtual and soft part, its additional term, and the hard spectrum integrated from the soft cut E, for an on-shell W of mass^2 S; units CF alpha_s / pi
printed(Mt, Mb, S, E) ->
    T = Mt * Mt, B = Mb * Mb, K = kal(S, T, B), Be = fun(X, Y) -> K / (T + X - Y) end, L = fun(X, Y) -> lg(Be(X, Y)) end, Q = fun(X) -> X * X end,
    Dl = fun(X) -> 4 * pq_eps:li2(2 * X / (1 + X)) end, {L0, B0} = {L(B, S), Be(B, S)}, {Lp, Bp} = {L(S, B), Be(S, B)}, {Lm, Bm} = {L(-S, B), Be(-S, B)}, D = (T - B) / 2 / S,
    G = fun(X) -> Y = kal(X, T, B), Y / 6 * (Q(T - B) + X * (T + B) - 2 * X * X) end,
    V = math:log(4 * E * E / S) * (L0 / B0 - 2) + math:log(T / S) * (Lp / B0 + D + 1) - math:log(B / S) * (Lm / B0 + D - 1) + (Lp * Lp + Dl(Bp) - Lm * Lm - Dl(Bm)) / B0
        + L0 / B0 + Lm / Bm + Lp / Bp - 4 - (K / 2 / S + Mt * Mb / K) * L0,
    Lo = 2 * E * (E + math:sqrt(E * E + S)), Max = Q(Mt - Mb), Half = (Max - S) / 2,
    Log = fun(X0, X1) -> {A, C} = {math:log(X0), math:log(X1)}, [{U, (C - A) / 24 * W * U} || J <- lists:seq(0, 11), {Z, W} <- pq_top_gluon:legendre(24), U <- [math:exp(A + (C - A) * (J + (Z + 1) / 2) / 12)]] end,
    H = lists:sum([begin
                       Kx = kal(X, T, B), Lx = 2 * math:log((T + B - X + Kx) / (2 * Mt * Mb)),
                       W * (G(X) / (X - S) * (Lx * (T + B - X) / Kx - 2) + (2 / X * Kx * (X * (T + B) - 2 * X * X - X * S - S * S) - (Q(T + B) - (T + B) * (3.5 * X + 1.5 * S) + 2 * X * X + X * S + S * S) * Lx) / 6)
                   end || {X, W} <- [{S + U, W} || {U, W} <- Log(Lo, Half)] ++ [{Max - U, W} || {U, W} <- Log(1.0e-12 * Half, Half)]]),
    [V / 2, -Mb * Mt / 4 * S * (S - T - B + 4 * Mt * Mb) * L0 / G(S), H / G(S)].
