%% H -> f fbar Z at one loop, its photons and H -> 4 mu (pq_h_ffz) against arXiv:hep-ph/0506120
-module(pq_h_ffz_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps).
own(Mh) -> #{alpha => 1 / 137.03599911, mw => 80.403, mz => 91.1876, gz => 2.4952, mh => Mh, me => 0.51099892e-3, mmu => 0.105658369, mtau => 1.77699, mu => 0.062, md => 0.083, ms => 0.215, mc => 1.5, mb => 4.7, mt => 174.2, gmu => 1.16637e-5}.
in(L) -> pq_h_ffz:input(#{parameters => own(130.0), lepton => L}).

%% the paper's formula for massive leptons needs the factor beta
printed_born_test() ->
    [begin P = in(L), B = math:sqrt(1 - 4 * M * M / S), near(B * pq_h_ffz:printed_born(S, C, P) / pq_h_ffz:born(S, C, P), 1.0, 1.0e-12) end
     || {L, M} <- [{muon, 0.105658369}, {tau, 1.77699}], S <- [20.0, 900.0], C <- [0.0, 0.7]].

double_test_() ->
    [fun() -> #{born := B, delta := D} = pq_h_ffz:double(R, C, pq_h_ffz:input(#{parameters => own(M), scheme => Sc})), near(1.0e8 * B, B0, 2.0e-5), near(D, D0, 1.0e-4) end
     || {Sc, M, R, C, B0, D0} <- [{gmu, 130.0, 1.0, 0.9, 0.04760, 10.5123}, {gmu, 130.0, 3.0, 0.5, 0.18788, 0.21159}, {gmu, 130.0, 38.0, 0.0, 0.09842, 0.02820},
                                  {alpha0, 120.0, 1.0, 0.9, 0.02019, 9.43022}, {alpha0, 120.0, 10.0, 0.0, 0.10698, 0.07586}, {alpha0, 120.0, 28.0, 0.5, 0.04353, 0.07976}]].

%% both directions of the lepton are equal
even_test() -> P = in(electron), [near(maps:get(one_loop, pq_h_ffz:double(5.0, 0.6, P)) / maps:get(one_loop, pq_h_ffz:double(5.0, -0.6, P)), 1.0, 1.0e-9)].

single_test() -> #{born := B, one_loop := O} = pq_h_ffz:single(1.0, in(electron)), near(1.0e9 * B, 3.330, 0.001), near(1.0e9 * O, 10.73, 0.006).

%% at small s the square of the photon's exchange is H -> Z gamma followed by gamma -> l- l+: s d Gamma / d s -> alpha / (3 pi) Gamma(H -> Z gamma), with the
%% width of another module, from other diagrams (pq_h_gamma)
z_gamma_test() ->
    P = pq_h_ffz:input(#{parameters => own(130.0), scheme => alpha0}), R = 0.1,
    Sq = lists:sum([W * maps:get(photon_square, D) * maps:get(born, D) || {C, W} <- pq_top_gluon:legendre(8), D <- [pq_h_ffz:double(R, C, P)]]),
    near(R * R * Sq / (pq_h_gamma:z_gamma_width(own(130.0)) / (3 * math:pi() * 137.03599911)), 1.0, 1.0e-3).

%% CompHEP's couplings
hard_test_() ->
    P = (own(130.0))#{alpha => 0.31345 * 0.31345 / (4 * math:pi()), mw => 91.1876 * math:sqrt(1 - 0.48076 * 0.48076)},
    [fun() -> near(1.0e7 * pq_h_ffz:hard(Cut, pq_h_ffz:input(#{parameters => P, scheme => alpha0, lepton => L})) / V, 1.0, 1.0e-4) end
     || {L, Cut, V} <- [{electron, {omega, 0.1}, 57.456}, {electron, 3, 10.395}, {muon, 1, 9.6862}, {tau, 2, 5.0085}, {tau, 10, 0.68272}]].

%% two on-shell bosons dominate far above the threshold: the products of widths with one and two resonances differ by the factor 2
four_test() ->
    P = pq_h_ffz:input(#{parameters => own(240.0)}), [A, B, C] = [pq_h_ffz:four(K, P) || K <- [complete, single, double]], near(B / (2 * C), 1.0, 0.03), near(A / C, 1.0, 0.04),
    near(pq_h_ffz:four(double, pq_h_ffz:input(#{parameters => own(150.0)})), 0.0, 1.0e-30).

domain_test() -> ?assertError({pq_h_ffz, {cut_below_the_lepton_mass, _}}, pq_h_ffz:hard(1, in(tau))).
