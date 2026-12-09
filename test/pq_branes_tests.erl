%% pq_branes (plan "brane theory and M-theory", BR5): brane actions from the background, exactly.
%%   - The Maldacena-Rey Wilson loop: a string in AdS5 ending on a quark and an antiquark at distance L: the
%%     Nambu-Goto Lagrangian of the profile z(x) from the pullback, its first integral, and the quadrature give
%%     E L / sqrt(lambda) = -4 pi^2 / Gamma(1/4)^4 (J. M. Maldacena, Phys. Rev. Lett. 80 (1998) 4859,
%%     arXiv:hep-th/9803002, https://arxiv.org/abs/hep-th/9803002; S.-J. Rey, J.-T. Yee, arXiv:hep-th/9803001,
%%     https://arxiv.org/abs/hep-th/9803001), here to 60 digits.
%%   - The D7-brane probe in AdS5 x S5 (A. Karch, E. Katz, JHEP 06 (2002) 043, arXiv:hep-th/0205236,
%%     https://arxiv.org/abs/hep-th/0205236): the flat embedding w = m solves its equation for every m, and the
%%     fluctuations' Lagrangian, expanded about it, gives the meson masses M^2 = 4 m^2 (n + 1)(n + 2) / L^4
%%     (M. Kruczenski, D. Mateos, R. C. Myers, D. J. Winters, JHEP 07 (2003) 049, arXiv:hep-th/0304032,
%%     https://arxiv.org/abs/hep-th/0304032), here to 30 digits.
-module(pq_branes_tests).
-include_lib("eunit/include/eunit.hrl").

wilson_loop_test_() ->
    {timeout, 300, fun() ->
        Z = {sym, z},
        G = pq_sugra:diag([{mul, [-1, {pow, Z, -2}]}, {pow, Z, -2}, {pow, Z, -2}]),
        L = pq_branes:lagrangian(G, [t, x, z], #{t => {sym, t}, x => {sym, x}, z => {sym, zf}}, [t, x], {x, [{zf, zp}]}),
        % L = sqrt(1 + z'^2) / z^2; the conserved quantity -1 / (z^2 sqrt(1 + z'^2)) = -1 / z*^2
        Same = fun(A, B) -> Vs = lists:usort(pq_symbolic:free_symbols(A) ++ pq_symbolic:free_symbols(B)),
                            R = fun(E) -> pq_radfun:from_ast(element(2, pq_symbolic:canonicalise(E)), Vs) end,
                            pq_radfun:equal(R(A), R(B)) end,
        Sq = {pow, {add, [1, {pow, {sym, zp}, 2}]}, {rat, 1, 2}},
        ?assert(Same(L, {mul, [Sq, {pow, {sym, zf}, -2}]})),
        ?assert(Same(pq_branes:first_integral(L, zf, zp), {mul, [-1, {pow, Sq, -1}, {pow, {sym, zf}, -2}]})),
        % with z* = 1, z' = sqrt(1 - z^4)/z^2; z^2 = sin(theta): L/2 = (1/2) int sqrt(sin), and the energy without the
        % two straight strings E / T = 2 ((1/2) int (1 - cos) / sin^(3/2) - 1), T = sqrt(lambda) / (2 pi)
        P = 220,
        Half = pq_mp:from({1, 2}, P),
        Hp = pq_mp:mul(pq_mp:pi(P), Half, P),
        Safe = fun(F) -> fun(T) -> case pq_mp:to_float(T) == 0.0 of true -> pq_mp:from(0, P); false -> F(T) end end end,
        {IL0, _} = pq_quad:integrate(Safe(fun(T) -> pq_mp:sqrt(pq_mp:sin(T, P), P) end), 0, Hp, P),
        {IE1, _} = pq_quad:integrate(Safe(fun(T) -> Sn = pq_mp:sin(T, P), Sh = pq_mp:sin(pq_mp:mul(T, Half, P), P),
                                                    pq_mp:divide(pq_mp:mul(pq_mp:from(2, P), pq_mp:mul(Sh, Sh, P), P),
                                                                 pq_mp:mul(Sn, pq_mp:sqrt(Sn, P), P), P) end), 0, Hp, P),
        IL = pq_mp:mul(IL0, Half, P),
        IE = pq_mp:sub(pq_mp:mul(IE1, Half, P), pq_mp:from(1, P), P),
        EL = pq_mp:divide(pq_mp:mul(pq_mp:from(2, P), pq_mp:mul(IE, IL, P), P), pq_mp:pi(P), P),
        G14 = pq_mp:gamma({1, 4}, P),
        G4 = pq_mp:mul(pq_mp:mul(G14, G14, P), pq_mp:mul(G14, G14, P), P),
        Want = pq_mp:neg(pq_mp:divide(pq_mp:mul(pq_mp:from(4, P), pq_mp:mul(pq_mp:pi(P), pq_mp:pi(P), P), P), G4, P)),
        ?assertEqual(pq_mp:to_string(Want, 60), pq_mp:to_string(EL, 60))
    end}.

d7_test_() ->
    {timeout, 600, fun() ->
        Rho = {sym, rho}, W = {sym, w}, Lr = {sym, l},
        R2 = {add, [{pow, Rho, 2}, {pow, W, 2}]},
        Up = {mul, [R2, {pow, Lr, -2}]}, Dn = {mul, [{pow, Lr, 2}, {pow, R2, -1}]},
        {Xs, Es, _} = pq_sugra:sphere(3, {mul, [Dn, {pow, Rho, 2}]}, "a"),
        G = pq_sugra:diag([{mul, [-1, Up]}, Up, Up, Up, Dn | Es] ++ [Dn, {mul, [Dn, {pow, W, 2}]}]),
        Coords = [t, x1, x2, x3, rho | Xs] ++ [w, phi],
        World = [t, x1, x2, x3, rho | Xs],
        Emb = maps:from_list([{C, {sym, C}} || C <- World] ++ [{w, {sym, wf}}, {phi, 0}]),
        pq_radfun:set_point(#{rho => 1, wf => 1, wp => 0, wt => 0, l => 1, m => 1, a1 => 0, a2 => 0}),
        try
            Lag = pq_branes:lagrangian(G, Coords, Emb, World, [{rho, [{wf, wp}]}, {t, [{wf, wt}]}]),
            {ok, L0} = pq_symbolic:subs(Lag, #{wt => 0}),
            EL = pq_branes:euler_lagrange(L0, rho, wf, wp, wpp),
            ?assertEqual({ok, 0}, pq_symbolic:canonicalise(element(2, pq_symbolic:subs(EL, #{wf => {sym, m}, wp => 0, wpp => 0})))),
            % a bent embedding is not a solution
            {ok, Bent} = pq_symbolic:subs(EL, #{wf => {add, [{sym, m}, {sym, rho}]}, wp => 1, wpp => 0}),
            ?assertNotEqual({ok, 0}, pq_symbolic:canonicalise(Bent)),
            Q = pq_branes:quadratic(Lag, rho, {wf, wp}, {sym, m}, [{wt, 0}]),
            % no mass term: the flat embedding is supersymmetric for every m
            ?assertEqual(0, maps:get({wf, wf}, Q)),
            % (C f')' + M^2 (-D_t) f = 0, the sphere's density a constant factor; m = l = 1; times (rho^2 + 1)^2 / rho^2
            Sd = {pow, {add, [1, {mul, [-1, {pow, {sym, a1}, 2}]}]}, {rat, 1, 2}},
            Rd = fun(E) -> {ok, X} = pq_symbolic:subs({mul, [E, {pow, Sd, -1}]}, #{m => 1, l => 1}),
                           pq_radfun:from_ast(element(2, pq_symbolic:canonicalise(X)), [a1, rho]) end,
            F = pq_radfun:from_ast(element(2, pq_symbolic:canonicalise({mul, [{pow, {add, [{pow, Rho, 2}, 1]}, 2}, {pow, Rho, -2}]})), [a1, rho]),
            Out = fun(X) -> pq_radfun:to_ast(pq_radfun:mul(X, F), [a1, rho]) end,
            C0 = Rd(maps:get({wp, wp}, Q)),
            Coefs = #{p2 => Out(C0), p1 => Out(pq_radfun:deriv(C0, 2)), p0 => 0, q => Out(pq_radfun:neg(Rd(maps:get({wt, wt}, Q))))},
            {ok, M2} = pq_ode:eigenvalues_sl(Coefs, rho, #{left => {0, larger}, right => larger, match => 1, range => {1, 90},
                                                          grid => 300, digits => 30}),
            ?assertEqual([pq_mp:to_string(pq_mp:from(4 * (N + 1) * (N + 2), 120), 30) || N <- [0, 1, 2, 3]], M2)
        after
            pq_radfun:clear_point()
        end
    end}.
