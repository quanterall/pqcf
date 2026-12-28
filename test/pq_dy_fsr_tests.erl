%% photons from the leptons of Z and W bosons (pq_dy_fsr) and the reader of parton densities (pq_pdf), without a real grid
-module(pq_dy_fsr_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps, {A, B}).

%% no cuts on the leptons, a luminosity that falls as a power of the mass
open(B) -> #{boson => B, pt => {0.0, 0.0}, window => {0.0, 1.0e9}, luminosity => [[0.0, -4.0] || _ <- lists:seq(1, case B of z -> 2; w -> 1 end)], range => {60.0, 300.0}, points => 100000, copies => 4}.

%% a photon joined to a lepton in every event leaves the mass of the pair: only 3 alpha / (4 pi) remains in each bin. The compensating
%% directions have the right sum in the mean, hence the small error
recombined_test_() ->
    {timeout, 60, fun() ->
        #{mass := M} = pq_dy_fsr:corrections((open(z))#{cone => 1.0e9, bins => 10}),
        [begin near(V, 0.75 / 137.03599911 / math:pi(), 6 * E + 1.0e-12), ?assert(E < 3.0e-5) end || {_, V, E} <- M]
    end}.

%% light leptons: the closed spectrum alpha / pi (1 + z^2) / (1 - z) (ln(z s / m^2) - 1), z = M^2 / s
spectrum_test_() ->
    {timeout, 60, fun() ->
        Ml = 0.01, {M0, G} = {91.1876, 2.4952}, L = math:log(300.0 / 60.0),
        #{mass := M} = pq_dy_fsr:corrections((open(z))#{ml => Ml, mass => {80.0, 104.0}, bins => 6, points => 400000, cut => 1.0e-6}),
        %% couplings of u and d quarks and leptons as in pq_dy_fsr
        Sw = 1 - math:pow(80.403 / M0, 2), F = 1 / (Sw * (1 - Sw)), Q = fun(Qf, I) -> {(I - Qf * Sw), -Qf * Sw} end,
        Born = fun(S) ->
            {Re, Im} = {S - M0 * M0, S * G / M0}, D = Re * Re + Im * Im, {Le, Rr} = Q(-1.0, -0.5),
            math:exp(-4.0 * math:log(math:sqrt(S) / 60.0) / L) * lists:sum([begin
                {Lq, Rq} = Q(Qf, I), lists:sum([begin K = F * A * B, Qf * Qf / S / S - 2 * Qf * K * Re / S / D + K * K / D end || A <- [Lq, Rq], B <- [Le, Rr]])
            end || {Qf, I} <- [{2 / 3, 0.5}, {-1 / 3, -0.5}]]) end,
        P = fun(Z, S) -> (1 + Z * Z) / (1 - Z) * (math:log(Z * S / Ml / Ml) - 1) end, Smax = 300.0 * 300.0, N = pq_top_gluon:legendre(16),
        Int = fun(Fn, A, B, K) -> lists:sum([W * (B - A) / K / 2 * Fn(A + (B - A) * (J + (1 + X) / 2) / K) || J <- lists:seq(0, K - 1), {X, W} <- N]) end,
        %% z = 1 - t^2 for the end point; the lower end of the virtual part is 4 m^2 / s, where the spectrum vanishes nearly
        Delta = fun(S1) -> Zm = S1 / Smax,
            Int(fun(T) -> Z = 1 - T * T, 2 * T * (P(Z, S1 / Z) * Born(S1 / Z) / Z - P(Z, S1) * Born(S1)) end, 0.0, math:sqrt(1 - Zm), 24)
                - Born(S1) * Int(fun(U) -> Z = math:exp(U), Z * P(Z, S1) end, math:log(4 * Ml * Ml / S1), math:log(Zm), 8) end,
        Al = 1 / 137.03599911 / math:pi(),
        [begin
             {A, B} = {math:pow(X - 2.0, 2), math:pow(X + 2.0, 2)}, near((V - 0.75 * Al) / (Al * Int(Delta, A, B, 6) / Int(Born, A, B, 6)), 1.0, 0.01 + 4 * abs(E / V))
         end || {X, V, E} <- M]
    end}.

%% the W's rate does not change
rate_test_() ->
    {timeout, 60, fun() ->
        #{mass := [{_, V, E}]} = pq_dy_fsr:corrections((open(w))#{mass => {0.0, 1000.0}, bins => 1}), near(V, 0.0, 4 * E + 1.0e-12)
    end}.

%% a grid with x f = 2 + x-logarithm squared, linear in ln Q^2: exact on equal steps, and errors outside
grid_test() ->
    Lx = [-6 + J || J <- lists:seq(0, 5)], Lq = [1.0, 2.0, 3.0], V = fun(X, Q) -> 2 + X * X + Q end, F = fun(X) -> io_lib:format("~.12e", [X]) end,
    Row = fun(L) -> [lists:join(" ", L), "\n"] end,
    File = filename:join(filename:basedir(user_cache, "pqcf_test"), "grid.dat"), ok = filelib:ensure_dir(File),
    ok = file:write_file(File, ["PdfType: central\nFormat: lhagrid1\n---\n", Row([F(math:exp(X)) || X <- Lx]), Row([F(math:exp(Q / 2)) || Q <- Lq]), "-1 1\n",
                                [Row([F(V(X, Q)), F(2 * V(X, Q))]) || X <- Lx, Q <- Lq], "---\n"]),
    Set = pq_pdf:load(File), ok = file:delete(File),
    [near(pq_pdf:xf(Id, math:exp(X), math:exp(Q / 2), Set), K * V(X, Q), 1.0e-9) || {Id, K} <- [{-1, 1}, {1, 2}], X <- [-5.0, -4.3, -2.5], Q <- [1.0, 1.7, 3.0]],
    ?assertError({pq_pdf, {outside_grid, _}}, pq_pdf:xf(1, 0.1, 10.0, Set)), ?assertError({pq_pdf, {outside_grid, _, _}}, pq_pdf:xf(1, 1.0e-5, 2.0, Set)).
