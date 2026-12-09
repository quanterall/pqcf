%% pq_sugra (plan "brane theory and M-theory", BR1): the classic solutions of eleven-dimensional and type IIB
%% supergravity solve their field equations exactly, and changed ones do not.
%%   M2: ds^2 = H^(-2/3) dx_(1,2)^2 + H^(1/3) (dr^2 + r^2 dOmega_7^2), H = 1 + k/r^6, G4 = d(H^-1) ^ dt ^ dy1 ^ dy2
%%   (M. J. Duff, K. S. Stelle, Phys. Lett. B 253 (1991) 113);
%%   M5: ds^2 = H^(-1/3) dx_(1,5)^2 + H^(2/3) (dr^2 + r^2 dOmega_4^2), H = 1 + k/r^3, G4 = 3k vol(S^4)
%%   (R. Güven, Phys. Lett. B 276 (1992) 49);
%%   AdS4 x S7 (radii L/2 and L, G4 = (6/L) vol(AdS4)) and AdS7 x S4 (2L and L, G4 = (3/L) vol(S^4))
%%   (P. G. O. Freund, M. A. Rubin, Phys. Lett. B 97 (1980) 233);
%%   AdS5 x S5 (radius L, F5 = (4/L) (vol(AdS5) + vol(S5)), up to the orientation) and the D3-brane
%%   (H = 1 + k/r^4, F5 = (1 + *) dt ^ dx1 ^ dx2 ^ dx3 ^ d(H^-1)) (G. T. Horowitz, A. Strominger, Nucl. Phys. B 360
%%   (1991) 197). In pq_forms's orientation the self-dual F5 has the sphere part with sign -1.
%%   Dp-branes (p = 0..6), the fundamental string and the NS5-brane in the ten-dimensional Einstein frame:
%%   ds^2 = H^(-(7-p)/8) dx_(1,p)^2 + H^((p+1)/8) dy_(9-p)^2, e^phi = H^((3-p)/4), F_(p+2) = d(H^-1) ^ dt ^ .., a = (3-p)/2;
%%   F1: H^(-3/4), H^(1/4), e^phi = H^(-1/2), H3 with a = -1; NS5: H^(-1/4), H^(3/4), e^phi = H^(1/2), magnetic H3
%%   (G. T. Horowitz, A. Strominger (1991); A. Dabholkar, G. W. Gibbons, J. A. Harvey, F. Ruiz Ruiz, Nucl. Phys. B 340
%%   (1990) 33; C. G. Callan, J. A. Harvey, A. Strominger, Nucl. Phys. B 359 (1991) 611);
%%   and from M-theory: the M2-brane wrapped on the circle is the fundamental string, the M2-brane smeared along it the
%%   D2-brane (P. K. Townsend, Phys. Lett. B 350 (1995) 184, arXiv:hep-th/9501068,
%%   https://arxiv.org/abs/hep-th/9501068).
%% Reviewed in K. S. Stelle, BPS branes in supergravity, arXiv:hep-th/9803116, https://arxiv.org/abs/hep-th/9803116.
-module(pq_sugra_tests).
-include_lib("eunit/include/eunit.hrl").

-define(K, {sym, k}).
-define(R, {sym, r}).
-define(L, {sym, l}).
-define(Z, {sym, z}).

s(X) -> {add, [1, {mul, [-1, {pow, {sym, X}, 2}]}]}.

solves(Theory, Metric, Coords, Fluxes) ->
    {ok, Res} = pq_sugra:check(Theory, Metric, Coords, Fluxes, #{}),
    maps:map(fun(_, V) -> length(V) end, Res).

all_zero(M) -> lists:all(fun(N) -> N =:= 0 end, maps:values(M)).

m2(Ea, Eb) ->
    H = {add, [1, {mul, [?K, {pow, ?R, -6}]}]},
    {Xs, Es, _} = pq_sugra:sphere(7, {mul, [{pow, ?R, 2}, {pow, H, Eb}]}, "a"),
    {pq_sugra:diag([{mul, [-1, {pow, H, Ea}]}, {pow, H, Ea}, {pow, H, Ea}, {pow, H, Eb} | Es]), [t, y1, y2, r | Xs],
     #{g4 => #{[t, y1, y2, r] => {mul, [6, ?K, {pow, ?R, -7}, {pow, H, -2}]}}}}.

m2_test_() ->
    {timeout, 600, fun() ->
        {G, C, F} = m2({rat, -2, 3}, {rat, 1, 3}),
        ?assert(all_zero(solves(eleven, G, C, F))),
        % the exponents of the D3-brane instead: not a solution
        {G2, C2, F2} = m2({rat, -1, 2}, {rat, 1, 2}),
        ?assertMatch(#{einstein := N} when N > 0, solves(eleven, G2, C2, F2))
    end}.

m5_test_() ->
    {timeout, 600, fun() ->
        M5 = fun(Coef) ->
            H = {add, [1, {mul, [?K, {pow, ?R, -3}]}]},
            {Xs, Es, _} = pq_sugra:sphere(4, {mul, [{pow, ?R, 2}, {pow, H, {rat, 2, 3}}]}, "a"),
            A = {pow, H, {rat, -1, 3}},
            solves(eleven, pq_sugra:diag([{mul, [-1, A]}, A, A, A, A, A, {pow, H, {rat, 2, 3}} | Es]), [t, y1, y2, y3, y4, y5, r | Xs],
                   #{g4 => #{Xs => {mul, [Coef, ?K, s(a1), {pow, s(a2), {rat, 1, 2}}]}}})
        end,
        ?assert(all_zero(M5(3))),
        ?assertMatch(#{einstein := N} when N > 0, M5(2))
    end}.

ads4_s7_test_() ->
    {timeout, 600, fun() ->
        Run = fun(Coef) ->
            {Xs, Es, _} = pq_sugra:sphere(7, {pow, ?L, 2}, "a"),
            A = {mul, [{rat, 1, 4}, {pow, ?L, 2}, {pow, ?Z, -2}]},
            % G4 = (6/L) vol(AdS4): (6/L) (L/2)^4 z^-4 = (3/8) L^3 z^-4
            solves(eleven, pq_sugra:diag([{mul, [-1, A]}, A, A, A | Es]), [t, x, y, z | Xs],
                   #{g4 => #{[t, x, y, z] => {mul, [Coef, {pow, ?L, 3}, {pow, ?Z, -4}]}}})
        end,
        ?assert(all_zero(Run({rat, 3, 8}))),
        ?assertMatch(#{einstein := 11}, Run({rat, 1, 2}))
    end}.

ads7_s4_test_() ->
    {timeout, 600, fun() ->
        {Xs, Es, _} = pq_sugra:sphere(4, {pow, ?L, 2}, "a"),
        A = {mul, [4, {pow, ?L, 2}, {pow, ?Z, -2}]},
        ?assert(all_zero(solves(eleven, pq_sugra:diag([{mul, [-1, A]}, A, A, A, A, A, A | Es]), [t, y1, y2, y3, y4, y5, z | Xs],
                                #{g4 => #{Xs => {mul, [3, {pow, ?L, 3}, s(a1), {pow, s(a2), {rat, 1, 2}}]}}})))
    end}.

ads5_s5_test_() ->
    {timeout, 600, fun() ->
        {Xs, Es, D} = pq_sugra:sphere(5, {pow, ?L, 2}, "a"),
        A = {mul, [{pow, ?L, 2}, {pow, ?Z, -2}]},
        Run = fun(Sign) ->
            solves(iib_f5, pq_sugra:diag([{mul, [-1, A]}, A, A, A, A | Es]), [t, x1, x2, x3, z | Xs],
                   #{f5 => #{[t, x1, x2, x3, z] => {mul, [4, {pow, ?L, 4}, {pow, ?Z, -5}]}, Xs => {mul, [Sign, 4, {pow, ?L, -1}, D]}}})
        end,
        ?assert(all_zero(Run(-1))),
        % the other orientation: Einstein's equations hold (they are quadratic), self-duality fails
        ?assertMatch(#{einstein := 0, self_dual := N} when N > 0, Run(1))
    end}.

d3_test_() ->
    {timeout, 600, fun() ->
        H = {add, [1, {mul, [?K, {pow, ?R, -4}]}]},
        {Xs, Es, _} = pq_sugra:sphere(5, {mul, [{pow, ?R, 2}, {pow, H, {rat, 1, 2}}]}, "a"),
        {_, _, D1} = pq_sugra:sphere(5, 1, "a"),
        B = {pow, H, {rat, -1, 2}},
        Run = fun(Coef) ->
            solves(iib_f5, pq_sugra:diag([{mul, [-1, B]}, B, B, B, {pow, H, {rat, 1, 2}} | Es]), [t, x1, x2, x3, r | Xs],
                   #{f5 => #{[t, x1, x2, x3, r] => {mul, [Coef, ?K, {pow, ?R, -5}, {pow, H, -2}]}, Xs => {mul, [-4, ?K, D1]}}})
        end,
        ?assert(all_zero(Run(4))),
        ?assertMatch(#{self_dual := N} when N > 0, Run(3))
    end}.

%% the sphere helper: S^n of radius R has Ricci = (n - 1)/R^2 g, in every dimension used above
sphere_test_() ->
    {timeout, 300, fun() ->
        [begin
             {Xs, Es, _} = pq_sugra:sphere(N, {pow, ?L, 2}, "a"),
             {ok, #{ricci := Ric}} = pq_geometry:curvature(pq_sugra:diag(Es), Xs, #{what => [ricci]}),
             [?assertEqual({ok, true}, pq_symbolic:equiv(lists:nth(I, lists:nth(I, Ric)),
                                                        {mul, [N - 1, {pow, ?L, -2}, lists:nth(I, Es)]}, #{}))
              || I <- lists:seq(1, N)]
         end || N <- [2, 4, 5, 7]]
    end}.

%%% Ten dimensions with the dilaton (check(dilatonic, ...)) and the reduction from eleven

k() -> {sym, k}.
r() -> {sym, r}.
hh(N) -> {add, [1, {mul, [k(), {pow, r(), -N}]}]}.
q(A, B) -> {rat, A, B}.

%% the Dp-brane, with the coefficient of its electric field strength and its coupling a
dp(P, Coef, A) ->
    H = hh(7 - P),
    {Xs, Es, _} = pq_sugra:sphere(8 - P, {mul, [{pow, r(), 2}, {pow, H, q(P + 1, 8)}]}, "a"),
    W = {pow, H, q(-(7 - P), 8)},
    Xp = [list_to_atom("x" ++ integer_to_list(I)) || I <- lists:seq(1, P)],
    {pq_sugra:diag([{mul, [-1, W]} | [W || _ <- Xp]] ++ [{pow, H, q(P + 1, 8)} | Es]), [t | Xp] ++ [r | Xs],
     #{exp_phi => {pow, H, q(3 - P, 4)}, forms => [{A, #{[t | Xp] ++ [r] => {mul, [Coef, k(), {pow, r(), -(8 - P)}, {pow, H, -2}]}}}]}}.

dp_branes_test_() ->
    {timeout, 900, fun() ->
        [begin {G, C, F} = dp(P, 7 - P, q(3 - P, 2)), ?assert(all_zero(solves(dilatonic, G, C, F))) end || P <- lists:seq(0, 6)],
        % the D3-brane with a dilaton coupling a = 1: its dilaton equation fails
        {G3, C3, F3} = dp(3, 4, q(1, 1)),
        ?assertMatch(#{dilaton := 1}, solves(dilatonic, G3, C3, F3)),
        % the D4-brane with its flux off by a factor: Einstein fails
        {G4, C4, F4} = dp(4, 2, q(-1, 2)),
        ?assertMatch(#{einstein := N} when N > 0, solves(dilatonic, G4, C4, F4))
    end}.

ns_branes_test_() ->
    {timeout, 600, fun() ->
        H6 = hh(6),
        {X7, E7, _} = pq_sugra:sphere(7, {mul, [{pow, r(), 2}, {pow, H6, q(1, 4)}]}, "a"),
        A1 = {pow, H6, q(-3, 4)},
        ?assert(all_zero(solves(dilatonic, pq_sugra:diag([{mul, [-1, A1]}, A1, {pow, H6, q(1, 4)} | E7]), [t, x, r | X7],
                                #{exp_phi => {pow, H6, q(-1, 2)},
                                  forms => [{q(-1, 1), #{[t, x, r] => {mul, [6, k(), {pow, r(), -7}, {pow, H6, -2}]}}}]}))),
        H2 = hh(2),
        {X3, E3, _} = pq_sugra:sphere(3, {mul, [{pow, r(), 2}, {pow, H2, q(3, 4)}]}, "a"),
        A5 = {pow, H2, q(-1, 4)},
        ?assert(all_zero(solves(dilatonic, pq_sugra:diag([{mul, [-1, A5]}, A5, A5, A5, A5, A5, {pow, H2, q(3, 4)} | E3]),
                                [t, x1, x2, x3, x4, x5, r | X3],
                                #{exp_phi => {pow, H2, q(1, 2)}, forms => [{q(-1, 1), #{X3 => {mul, [2, k(), {pow, s(a1), q(1, 2)}]}}}]})))
    end}.

%% eleven dimensions: the dilatonic equations with a = 0 and no dilaton agree with check(eleven, ...) on the M2-brane;
%% reduced on the circle, the wrapped M2-brane is the fundamental string and the smeared one the D2-brane
from_m_theory_test_() ->
    {timeout, 900, fun() ->
        {G, C, #{g4 := G4} = F} = m2({rat, -2, 3}, {rat, 1, 3}),
        ?assert(all_zero(solves(dilatonic, G, C, #{forms => [{0, G4}]}))),
        ?assert(all_zero(solves(eleven, G, C, F))),
        {Gr, Cr, Fr} = pq_sugra:kk_reduce(G, C, y2, G4),
        ?assertMatch(#{exp_phi := _, forms := [{{rat, -1, 1}, _}]}, Fr),
        ?assert(all_zero(solves(dilatonic, Gr, Cr, Fr))),
        H5 = hh(5),
        {X6, E6, _} = pq_sugra:sphere(6, {mul, [{pow, r(), 2}, {pow, H5, q(1, 3)}]}, "a"),
        B = {pow, H5, q(-2, 3)},
        Gs = pq_sugra:diag([{mul, [-1, B]}, B, B, {pow, H5, q(1, 3)}, {pow, H5, q(1, 3)} | E6]),
        Cs = [t, y1, y2, z, r | X6],
        G4s = #{[t, y1, y2, r] => {mul, [5, k(), {pow, r(), -6}, {pow, H5, -2}]}},
        ?assert(all_zero(solves(eleven, Gs, Cs, #{g4 => G4s}))),
        {Gd, Cd, Fd} = pq_sugra:kk_reduce(Gs, Cs, z, G4s),
        ?assertMatch(#{forms := [{{rat, 1, 2}, _}]}, Fd),
        ?assert(all_zero(solves(dilatonic, Gd, Cd, Fd))),
        % the reduced metric is the D2-brane's of dp/3
        {Gd2, _, _} = dp(2, 5, q(1, 2)),
        [?assert(same_rad(lists:nth(I, lists:nth(I, Gd)), lists:nth(I, lists:nth(I, Gd2)))) || I <- lists:seq(1, 10)]
    end}.

%% equal as elements of pq_radfun (pq_symbolic:equiv does not decide radicals)
same_rad(A, B) ->
    Vars = lists:usort(pq_symbolic:free_symbols(A) ++ pq_symbolic:free_symbols(B)),
    Rd = fun(E) -> {ok, C} = pq_symbolic:canonicalise(E), pq_radfun:from_ast(C, Vars) end,
    pq_radfun:equal(Rd(A), Rd(B)).
