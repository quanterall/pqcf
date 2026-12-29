-module(pq_w_shift_tests).
-include_lib("eunit/include/eunit.hrl").

small() -> #{steps => 800, bins => 35}.

%% without photons the fit gives back the mass, also a changed one
closure_test() ->
    O = small(), ?assert(abs(pq_w_shift:shift(0, 0, O)) < 1.0e-6), W = 80.423,
    A = pq_w_shift:share(0, O#{mw => W + 0.05}), B = pq_w_shift:share(0, O), U = pq_w_shift:share(0, O#{mw => W + 0.1}),
    Z = lists:zip3(A, B, U), Up = lists:sum([(X - Y) * (V - Y) / Y || {X, Y, V} <- Z]) / lists:sum([(V - Y) * (V - Y) / Y || {_, Y, V} <- Z]), ?assert(abs(Up - 0.5) < 0.01).

%% one photon moves the mean logarithm of the transverse mass by L int dx (1 + x^2) / (1 - x) log(x) / 2 = - L (pi^2 / 6 - 5 / 8);
%% the number of events above m gives it as an integral over log m
mean_test() ->
    O = (small())#{range => {0.02, 300.0}, steps => 1500}, [N0, N1] = [[N || {_, N} <- pq_w_shift:spectrum(K, O)] || K <- [0, 1]], H = math:log(300.0 / 0.02) / 1500,
    Mean = H * lists:sum([(A - B) || {A, B} <- lists:zip(N1, N0)]) / hd(N0), L = pq_w_shift:strength(O),
    ?assert(abs(Mean / L / (5 / 8 - math:pi() * math:pi() / 6) - 1) < 0.02).

%% https://arxiv.org/abs/hep-ph/0303102: about 110 MeV at first order with a detector, -9.4 MeV for the higher orders; ours have no detector
size_test_() -> {timeout, 60, fun() ->
    O = small(), A = pq_w_shift:shift(0, 1, O), B = pq_w_shift:shift(1, all, O), ?assert(abs(A - 0.0959) < 0.002), ?assert(abs(B + 0.0063) < 4.0e-4)
end}.
