#!/usr/bin/env escript
%% Light-by-light scattering against arXiv:hep-ph/0611188 (https://arxiv.org/abs/hep-ph/0611188) and arXiv:0911.5634
%% (https://arxiv.org/abs/0911.5634): the printed form factors, amplitudes, integrals and total cross section, and the curves.
%% Run from the repository's root after rebar3 compile:   escript comparison/sanc/lbl_sanc.escript
%% PQCF: pq_lbl, pq_lbl_low, pq_loop64.
-import(pq_loop64, [b0/2, c0/2, d0/3, cadd/2, csub/2, cscale/2, cmul/2, cdiv/2, cneg/1, csum/1, clog/1, csqrt/1, li2/1]).

main(_) ->
    true = code:add_patha("_build/default/lib/pq/ebin"),
    Dir = filename:dirname(escript:script_name()),
    [begin {ok, M, B} = compile:file(filename:join(Dir, F), [binary]), {module, M} = code:load_binary(M, F, B) end || F <- ["sanc", "lbl_sanc_published"]],
    forms(), massive(), limits(), box(), table(), total(), figure1(), figure2().

f(X, D) -> case sanc:f(X, D) of [[$- | R]] -> ["−", R]; [$- | R] -> ["−", R]; T -> T end.
c({R, I}, D) -> [f(R + 0.0, D), case I < -0.5 * math:pow(10, -D) of true -> " − "; false -> " + " end, f(abs(I), D), " i"].
sci(X) -> lists:flatten(string:replace(io_lib:format("~.4e", [float(X)]), "-", "−", all)).
signs(T) -> [case C of $- -> "−"; _ -> C end || C <- T].
sci2({R, I}) when abs(I) < 1.0e-6 * abs(R) -> sci(R);
sci2({R, I}) -> [sci(R), case I < 0 of true -> " − "; false -> " + " end, sci(abs(I)), " i"].
far(X, Y) -> {R, I} = csub(X, Y), {A, B} = Y, math:sqrt((R * R + I * I) / (A * A + B * B)).
small(X) when X < 1.0e-15 -> "< 1e-15"; small(X) -> io_lib:format("~.2e", [X]).

%%% massless fermions

%% the printed amplitudes of hep-ph/0611188
massless(S, T, U) ->
    Pi = math:pi(), Lt = math:log(-T / S), Lu = math:log(-U / S), D = Lu - Lt,
    F = fun(X, Y, L) -> R = (X - S) / Y, {-1 - R * L - (0.5 - S * X / Y / Y) * L * L, -Pi * R - Pi * R * L - 2 * Pi * X * X / Y / Y * L} end,
    #{'++++' => {1.0, 0.0}, '+++-' => {1.0, 0.0}, '+-+-' => F(T, U, Lt), '+--+' => F(U, T, Lu),
      '++--' => {-1 + (T - U) / S * D - (0.5 - U * T / S / S) * (D * D + Pi * Pi), 0.0}}.

forms() ->
    Rows = [begin
                U = -S - T, A = math:log(-T / S), B = math:log(-U / S),
                F = fun(N) -> [X, Y] = [lbl_sanc_published:form(N, S, T, U, math:pi(), A, B, J) || J <- [0, 1]], {X, Y - X} end,
                Q = fun(L) -> cscale(0.25, csum([cscale(K, F(N)) || {K, N} <- L])) end,
                H = #{'++++' => Q([{S * S, 1}, {T * T, 2}, {U * U, 3}, {2 * S * S, 5}, {2 * S * U, 7}, {-2 * S * U, 9}, {S * S, 10}]),
                      '+++-' => Q([{-S * S, 5}, {-S * U, 7}, {S * U, 9}, {-S * S, 10}]), '+-+-' => Q([{U * U, 3}, {-2 * S * U, 9}, {S * S, 10}]),
                      '+--+' => Q([{T * T, 2}, {2 * S * U, 7}, {S * S, 10}]), '++--' => Q([{S * S, 1}, {2 * S * S, 5}, {S * S, 10}])},
                M = massless(S, T, U),
                % PQCF: all helicities incoming in the paper's labels, a light fermion, 1/8 of the amplitude
                #{pppp := P1, pmpm := P2, pmmp := P3, pppm := P4, ppmm := P5} = pq_lbl:amplitudes(S, T, #{alpha => 1.0, mw => none, fermions => [{1.0e-6, 1, 1.0}]}),
                Own = #{'++++' => P5, '+++-' => P4, '+-+-' => P2, '+--+' => P3, '++--' => P1},
                [[f(T, 1), signs(atom_to_list(K)), c(maps:get(K, H), 6), c(maps:get(K, M), 6), c(cscale(1 / 8, maps:get(K, Own)), 6)]
                 || K <- ['++++', '+++-', '+-+-', '+--+', '++--']]
            end || {S, T} <- [{1.0, -0.3}, {1.0, -0.7}]],
    sanc:table("Massless fermions: amplitudes at s = 1", ["t", "helicities", "from the printed form factors", "printed", "PQCF"], lists:append(Rows)).

%%% massive loops: the printed amplitudes of 0911.5634, K = 4/3 for the W boson and 1/2 for a fermion, with the integrals of PQCF

massive() ->
    M = 80.22, M2 = M * M,
    Rows = [begin
                S = E * E, U = -S - T,
                #{pppp := A, pmpm := B, pmmp := C, pppm := X, ppmm := Y} = pq_lbl:amplitudes(S, T, Par),
                L = [{"++++", A, conserve(S, U, T, M2, K)}, {"+--+", B, conserve(U, S, T, M2, K)}, {"+-+-", C, conserve(T, U, S, M2, K)},
                     {"+++-", X, pppm(S, T, U, M2)}, {"++--", Y, csub({1.0, 0.0}, cscale(2 * M2 * M2, csum([d0(U, T, M2), d0(S, U, M2), d0(S, T, M2)])))}],
                [[Name, f(E, 0), signs(N), c(H, 6), c(cscale(1 / Z, O), 6), small(far(cscale(1 / Z, O), H))] || {N, O, H} <- L]
            end || {Name, Par, K, Z} <- [{"W", #{alpha => 1.0, mw => M, fermions => []}, 4 / 3, -12}, {"fermion", #{alpha => 1.0, mw => none, fermions => [{M, 1, 1.0}]}, 0.5, 8}],
                   {E, T} <- [{500.0, -70000.0}, {100.0, -3000.0}]],
    sanc:table("Loops with the mass 80.22 GeV: amplitudes", ["loop", "energy, GeV", "helicities", "printed", "PQCF", "relative difference"], lists:append(Rows)).

conserve(A, B, C, M, K) ->
    X = B * C / (A * A), Last = 2 * M * A * (M / A - K) + case K > 1 of true -> 2 * A * A / 3; false -> 0 end,
    csum([{-1.0, 0.0}, cscale((B - C) / A, csub(b0(B, M), b0(C, M))), cscale(4 * M / A + 2 * (X - K), cadd(cscale(B, c0(B, M)), cscale(C, c0(C, M)))),
          cscale(-Last, csum([d0(A, C, M), d0(A, B, M), d0(B, C, M)])), cscale(-B * C * (4 * M / A + X - K), d0(B, C, M))]).

pppm(S, T, U, M) ->
    Q = S * S + T * T + U * U,
    csum([{1.0, 0.0}, cscale(-M * Q, csum([cscale(1 / U / T, c0(S, M)), cscale(1 / S / U, c0(T, M)), cscale(1 / S / T, c0(U, M))])),
          cscale(-M, csum([cscale(2 * M + S * T / U, d0(S, T, M)), cscale(2 * M + S * U / T, d0(S, U, M)), cscale(2 * M + U * T / S, d0(U, T, M))]))]).

%%% scalar integrals

limits() ->
    S = 1.0, T = -0.3, U = -0.7, M = 1.0e-10, Pi = math:pi(), Lt = math:log(-T), Lu = math:log(-U), Lm = math:log(M),
    Sq = fun(Z) -> cmul(Z, Z) end, A = math:log(-M / T), B = math:log(-M / U),
    L = [{"C0(s)", cscale(-0.5 / S, Sq({Lm, Pi})), c0(S, M)}, {"C0(t)", cscale(-0.5 / T, Sq({Lm - Lt, 0.0})), c0(T, M)}, {"C0(u)", cscale(-0.5 / U, Sq({Lm - Lu, 0.0})), c0(U, M)},
         {"D0(s, t)", cscale(2 / S / T, {A * A + A * Lt - Pi * Pi / 2, Pi * A}), d0(S, T, M)}, {"D0(u, t)", cscale(2 / U / T, {Lm * Lm - Lm * (Lt + Lu) - Pi * Pi / 2 + Lt * Lu, 0.0}), d0(U, T, M)},
         {"D0(s, u)", cscale(2 / S / U, {B * B + B * Lu - Pi * Pi / 2, Pi * B}), d0(S, U, M)}],
    sanc:table("Scalar integrals for a small mass, m² = 1e-10 s, t = −0.3 s", ["integral", "printed", "PQCF"], [[N, c(P, 4), c(O, 4)] || {N, P, O} <- L]).

%% the printed D0; Theta multiplies its last term
d0_printed(Q, P, M2, Theta) ->
    M = {M2, -1.0e-10 * M2}, One = {1.0, 0.0}, Rt = fun(K) -> csqrt(csub(One, cscale(4 * K, M))) end,
    A1 = Rt(1 / Q), A2 = Rt(1 / P), A3 = Rt((Q + P) / (Q * P)), T3 = cadd(One, A3), S1 = cadd(A1, A3), S2 = cadd(A2, A3),
    A33 = cdiv(cscale(4 * (Q + P) / (Q * P), M), T3), A23 = cdiv(cscale(4 / Q, M), S2), A13 = cdiv(cscale(4 / P, M), S1),
    Half = fun(Z) -> L = clog(cdiv(Z, T3)), cscale(-0.5, cmul(L, L)) end,
    Sum = csum([li2(cdiv(T3, S1)), cneg(li2(cdiv(A33, A13))), li2(cdiv(T3, S2)), cneg(li2(cdiv(A33, A23))), cneg(li2(cneg(cdiv(A33, S1)))), cneg(li2(cneg(cdiv(A33, S2)))),
                cneg(li2(cneg(cdiv(A13, T3)))), cneg(li2(cneg(cdiv(A23, T3)))), Half(A13), Half(A23), {-math:pi() * math:pi() / 3, 0.0},
                cmul({0.0, 2 * math:pi() * Theta}, clog(cadd(One, cdiv(One, A3))))]),
    {_, Im} = S1, {cscale(-2 / (Q * P), cdiv(Sum, A3)), Im}.

box() ->
    M2 = 80.22 * 80.22,
    sanc:table("D0 of 0911.5634 for m = 80.22 GeV, in 1/GeV⁴", ["Q², P² in GeV²", "step", "printed", "printed, without the last term", "PQCF"],
        [begin {With0, Im} = d0_printed(Q, P, M2, 0), Th = case Im < 0 of true -> 1; false -> 0 end, {With, _} = d0_printed(Q, P, M2, Th),
               [[f(Q, 0), ", ", f(P, 0)], integer_to_list(Th), sci2(With), sci2(With0), sci2(d0(Q, P, M2))]
         end || {Q, P} <- [{250000.0, -70000.0}, {30000.0, -9000.0}, {10000.0, -3000.0}, {-70000.0, -180000.0}]]).

%%% the table of integrals and the total cross section

table() ->
    sanc:table("Integrals of hep-ph/0611188 over 0 < x < 1", ["integrand", "printed", "calculated", "difference"],
        [begin V = unit(F), [N, f(P, 10), f(V, 10), small(abs(V - P))] end || {N, F, P} <- lbl_sanc_published:integrals()]).

%% double exponential rule on (0, 1) with 1 - x exact
unit(F) ->
    H = 1 / 16,
    H * lists:sum([begin
                       E = math:exp(-math:pi() * math:sinh(K * H)), X = 1 / (1 + E), Y = E / (1 + E), L = math:log(Y),
                       G = case X < 0.05 of true -> lists:foldl(fun(N, A) -> A * X + 1 / (N + 2) end, 0.0, lists:seq(14, 0, -1)); false -> (-L / X - 1) / X end,
                       math:pi() * math:cosh(K * H) * X * Y * F(X, math:log(X), L, 1 + X * G, G)
                   end || K <- lists:seq(-80, 80)]).

total() ->
    P2 = math:pi() * math:pi(), Z3 = 1.2020569031595942, Z5 = 1.0369277551433699,
    Bracket = 108 / 5 + 13 / 2 * P2 - 8 * P2 * Z3 + 148 / 225 * P2 * P2 - 24 * Z5,
    % omega^2/alpha^4 dsigma/dcos = 1/(8 pi) sum |H|^2, over all angles, with x = -t/s, y = -u/s and both exact near 0;
    % below 1e-7 the amplitude that vanishes there is left out
    Ln = fun(X, Y) when Y < 1.0e-3 -> -Y * (1 + Y * (1 / 2 + Y * (1 / 3 + Y * (1 / 4 + Y / 5)))) ; (X, _) -> math:log(X) end,
    F = fun(X, Y) when Y < 1.0e-7 -> {X * 0.0, 0.0};
           (X, Y) -> L = Ln(X, Y), R = (X + 1) / Y, Pi = math:pi(), {-1 - R * L - (0.5 + X / Y / Y) * L * L, -Pi * R - Pi * R * L - 2 * Pi * X * X / Y / Y * L} end,
    Sq = fun({A, B}) -> A * A + B * B end,
    Sum = fun(X, Y) -> D = Ln(Y, X) - Ln(X, Y), P = -1 + (Y - X) * D - (0.5 - X * Y) * (D * D + P2), 10 + 2 * (P * P + Sq(F(X, Y)) + Sq(F(Y, X))) end,
    H = 1 / 32,
    V = 2 * H / (8 * math:pi()) * lists:sum([begin E = math:exp(-math:pi() * math:sinh(K * H)), X = 1 / (1 + E), Y = E / (1 + E),
                                                   math:pi() * math:cosh(K * H) * X * Y * Sum(X, Y) end || K <- lists:seq(-120, 120)]),
    sanc:table("Total cross section for massless fermions, times ω²/α⁴", ["", "value"],
        [["printed total, with α⁴ for e⁸", f(Bracket / 2 / math:pi(), 4)], ["integral of the printed differential cross section", f(V, 4)], ["half of it", f(V / 2, 4)]]).

%%% curves; |cos theta| < cos 30 degrees

%% {(++), (+-)} in fb, with the factor 1/2 for identical photons
sigma(E, Par) ->
    N = 24, H = math:atanh(math:sqrt(3) / 2) / N,
    V = [begin X = math:tanh(K * H), #{s0 := A, s22 := B} = pq_lbl:cross_sections(E * E, X, Par),
               W = case K of 0 -> 1; N -> 1; _ -> 2 + 2 * (K rem 2) end * 2 * H / 3 * (1 - X * X), {W * (A + B), W * (A - B)} end || K <- lists:seq(0, N)],
    {lists:sum([A || {A, _} <- V]), lists:sum([B || {_, B} <- V])}.

quarks(Mu, Mc, Mt, Md, Ms, Mb) -> [{M, 3, 2 / 3} || M <- [Mu, Mc, Mt]] ++ [{M, 3, 1 / 3} || M <- [Md, Ms, Mb]].

figure1() ->
    O = 1.0e-3, F = [{O, 1, 1.0} || _ <- [e, mu, tau]] ++ quarks(O, O, 120.0, O, O, O),
    Rows = [begin Get = fun(Al) -> element(I, sigma(float(E), #{alpha => Al, mw => 80.22, fermions => F})) end, A = Get(1 / 137.036), B = Get(1 / 128),
                  [H, integer_to_list(E), f(V, 2), f(A, 2), f(B, 2), f(100 * (B / V - 1), 1)] end
            || {I, H, C} <- [{1, "++", fig1_pp}, {2, "+−", fig1_pm}], {E, V} <- lbl_sanc_published:curve(C)],
    sanc:table("Figure 1 of 0911.5634: cross section in fb", ["helicities", "energy, GeV", "figure", "PQCF, α = 1/137.036", "PQCF, α = 1/128", "difference to 1/128, per cent"], Rows).

figure2() ->
    F = [{0.51099892e-3, 1, 1.0}, {0.105658369, 1, 1.0}, {1.77699, 1, 1.0}] ++ quarks(0.062, 1.5, 120.0, 0.083, 0.215, 4.7),
    [sanc:table(Title, ["energy, GeV", "figure", "PQCF", "twice PQCF", "difference to twice, per cent"],
         [begin {A, B} = sigma(float(E), #{alpha => 1 / 128, mw => W, fermions => F}), S = (A + B) / 2,
                [io_lib:format("~p", [E]), Fmt(V), Fmt(S), Fmt(2 * S), f(100 * (2 * S / V - 1), 1)] end || {E, V} <- lbl_sanc_published:curve(C)])
     || {Title, C, W, Fmt} <- [{"Figure 2 of 0911.5634, low energy, fermions: cross section in fb", fig2_low, none, fun sci/1},
                               {"Figure 2 of 0911.5634, high energy, all loops: cross section in fb", fig2_high, 80.22, fun(X) -> f(X, 2) end}]].
