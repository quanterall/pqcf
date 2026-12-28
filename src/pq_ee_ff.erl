%% e- e+ -> f fbar at one loop with a massive f, on-shell scheme with alpha(0), 't Hooft-Feynman gauge, a massless electron: form factors and
%% cross sections as in https://arxiv.org/abs/hep-ph/0207156, for all fermions f but the electron's own exchange in the t channel.
%%
%% The amplitude of an electron's chirality is <gamma_mu> times gamma^mu (L PL + R PR) + (p1 - p2)^mu / m (DL PL + DR PR); the loop part is
%% in units of alpha / (4 pi) and of the W's mass. It consists of the bosons' self-energies, the vertices (pq_ee_vertex, for the electron
%% the massless ones of pq_cc_oneloop), and boxes (pq_ee_box). Everything that does not depend on the angle is calculated once.
%%
%% Options: rs (GeV), cos (a number or a list; then the results are lists), f (t, b, tau, mu, e, nu, u, d), masses, la (the photon's mass,
%% GeV), parts, gz (the Z's width in the lowest order, GeV), soft (largest energy of soft photons, GeV), conversion (pb GeV^2).
-module(pq_ee_ff).
-export([fields/6, parameters/1, amplitude/1, form_factors/1, cross_section/1, improved/1, running/2, soft/2]).
-import(pq_ee_int, [add/2, sub/2, mul/2, sc/2, dv/2, sum/1]).
-import(pq_ee_vertex, [pad/2, psc/2]).

-type complex() :: {float(), float()}.
-define(PI, 3.141592653589793).
-define(NONE, {0.0, {0.0, 0.0}}).
-define(ALL, [self, weak, ffqed, eeqed, zz, ww, aa, za]).

%% the paper's masses; its Higgs boson's mass, 120 GeV, is not stated and follows from the numbers
-spec parameters(map()) -> map().
parameters(O) ->
    maps:merge(maps:merge(#{mw => 80.4514958, mz => 91.1867, mh => 120.0, mt => 173.8, mb => 4.7, mc => 1.5, ms => 0.215, mu => 0.062, md => 0.083, me => 0.51099891e-3, la => 1.0,
                            alpha => 1 / 137.03599976, gf => 1.16637e-5, conversion => 0.38937966e9, gz => 0.0, parts => ?ALL}, channel(maps:get(f, O, t))), O).

%% q, i3, colours, mass and the partner's mass, GeV
channel(F) ->
    {Q, I, N, M, Mp} = case F of
        t -> {2 / 3, 0.5, 3, 173.8, 4.7}; b -> {-1 / 3, -0.5, 3, 4.7, 173.8}; u -> {2 / 3, 0.5, 3, 0.1, 0.01}; d -> {-1 / 3, -0.5, 3, 0.1, 0.01};
        tau -> {-1.0, -0.5, 1, 1.77705, 0.0001}; mu -> {-1.0, -0.5, 1, 0.106, 0.0001}; e -> {-1.0, -0.5, 1, 0.01, 0.0001}; nu -> {0.0, 0.5, 1, 0.01, 0.0001}
    end,
    #{q => Q, i3 => I, nc => N, mf => M, mp => Mp}.

each(O, F) -> P = parameters(O), B = base(P), case maps:get(cos, P) of L when is_list(L) -> [F(P, C, at(B, C)) || C <- L]; C -> F(P, C, at(B, C)) end.

%%% Results

%% {poles, [[L, R, DL, DR] for a left- and a right-handed electron]}
-spec amplitude(map()) -> term().
amplitude(O) -> each(O, fun(_, _, A) -> {lists:max([abs(P) || R <- A, {P, _} <- R]), finite(A)} end).
finite(A) -> [[X || {_, X} <- R] || R <- A].

%% LL, QL, LQ, QQ, and LD, QD in GeV^-2; not for neutrinos, where the couplings to Q vanish
-spec form_factors(map()) -> #{atom() => complex()} | [#{atom() => complex()}].
form_factors(O) ->
    each(O, fun(#{q := Q, mw := W, mz := Mz, mf := Mf} = P, _, A) ->
        #{ll := Ll, ql := Ql, lq := Lq, qq := Qq, ld := Ld, qd := Qd} = products(P, finite(A)), S2 = 1 - W * W / Mz / Mz, De = 2 * S2, Df = -2 * Q * S2, Lf = 2 * maps:get(i3, P), K = -2 / Lf / Mf / Mf,
        #{ll => sc(-1 / Lf, Ll), ql => sc(1 / De / Lf, Ql), lq => sc(-1 / Df, Lq), qq => sc(1 / De / Df, Qq), ld => sc(-K, Ld), qd => sc(K / De, Qd)}
    end).
%% form factors times their couplings: electron L -1, Q 2 s^2; f L 2 I3, Q -2 Q s^2
products(#{mw := W, mz := Mz, rs := E}, [[Al, Ar, Ad, _], [Bl, Br, Bd, _]]) ->
    C2 = W * W / Mz / Mz, S2 = 1 - C2, K = 4 * S2 * C2 * S2 * (E * E / W / W - 1 / C2), T = fun(X, Y) -> sc(K, sub(X, Y)) end, Z = {0.0, 0.0},
    #{qq => T(Br, Z), lq => T(Ar, Br), ql => T(Bl, Br), ll => T(sub(Al, Ar), sub(Bl, Br)), ld => T(Ad, Bd), qd => T(Bd, Z)}.

%% d sigma / d cos in pb, with the photon's vacuum polarisation: lowest order, interference with the loops, soft photons (0 without the option soft)
-spec cross_section(map()) -> #{atom() => float()} | [#{atom() => float()}].
cross_section(O) ->
    each(maps:merge(#{parts => [vac | ?ALL]}, O), fun(#{rs := E, mw := W, alpha := Al} = P, C, A) ->
        B = born(P), Bo = squares(P, C, B, B) * math:pow(4 * ?PI * Al, 2),
        #{born => Bo, loops => 2 * squares(P, C, B, finite(A)) * math:pow(4 * ?PI * Al, 2) * Al / 4 / ?PI,
          soft => case P of #{soft := Eg} -> Bo * Al / 4 / ?PI * soft(P#{cos := C}, Eg * W / W); _ -> 0.0 end, rs => E, cos => C}
    end).

born(#{rs := E, mw := W, mz := Mz, q := Q, i3 := I, gz := Gz}) ->
    S = E * E / W / W, Z = Mz * Mz / W / W, S2 = 1 - 1 / Z, Sc = math:sqrt(S2 / Z), G = fun(Qf, If) -> (If - S2 * Qf) / Sc end, D = {S - Z, Gz * Mz / W / W},
    [[add({-Q / S, 0.0}, dv({Gq * Ge, 0.0}, D)) || Gq <- [G(Q, I), G(Q, 0)]] ++ [{0.0, 0.0}, {0.0, 0.0}] || Ge <- [G(-1.0, -0.5), G(-1.0, 0)]].

%% summed over spins, with flux and phase space; the couplings e^4 are left out
squares(#{rs := E, mw := W, mf := Mf, nc := Nc, conversion := Pb}, Cs, As, Bs) ->
    S = E * E / W / W, M = Mf * Mf / W / W, B = math:sqrt(1 - 4 * M / S), Pb * B * Nc / (32 * ?PI * S * W * W) * spins(S, M, M - S / 2 * (1 - B * Cs), As, Bs).
spins(S, M, T, As, Bs) ->
    U = 2 * M - S - T, Re = fun({A, B}, {C, D}) -> A * C + B * D end,
    lists:sum([begin
                   {Cu, Ct} = case H of l -> {U, T}; r -> {T, U} end,
                   Re(L1, L2) * (Cu - M) * (Cu - M) + Re(R1, R2) * (Ct - M) * (Ct - M) + (Re(L1, R2) + Re(R1, L2)) * M * S - 2 * (T * U - M * M) * (Re(add(L1, R1), D2) + Re(add(L2, R2), D1))
               end || {H, [L1, R1, D1 | _], [L2, R2, D2 | _]} <- lists:zip3([l, r], As, Bs)]).

%% photons below Eg GeV in units of alpha / (4 pi) times the lowest order, with the photon's mass la
-spec soft(map(), float()) -> float().
soft(O, Eg) ->
    #{rs := E, mf := Mf, me := Me, q := Q, la := La, cos := C} = parameters(O), S = E * E, M = Mf * Mf, B = math:sqrt(1 - 4 * M / S), T = S / 4 * (1 - B * C), U = S / 4 * (1 + B * C), H = E / 2,
    pq_top_weak:soft({[{1.0, H, Me * Me}, {-1.0, H, Me * Me}, {Q, H, M}, {-Q, H, M}], [{1, 2, S / 2}, {1, 3, T}, {1, 4, U}, {2, 3, U}, {2, 4, T}, {3, 4, S / 2 - M}]}, Eg, {La * La, 1}).

%% d sigma / d cos in pb of the improved Born approximation: effective couplings rho and kappa as products, the Fermi constant for the Z's
%% exchange with a width that grows with s, and alpha(s) / alpha = {Re, Im} given as alpha_s; dr: Delta r. Without the parts with photons.
%% change: a function applied to the form factors times couplings (products/2), to test a published value.
-spec improved(map()) -> float() | [float()].
improved(O) ->
    each(maps:merge(#{parts => [self, weak, zz, ww]}, O), fun(#{rs := E, mw := W, mz := Mz, mf := Mf, q := Q, i3 := I, alpha := Al, gf := Gf, gz := Gz, dr := Dr, alpha_s := A} = P, C, Am) ->
        F = (maps:get(change, P, fun(Y) -> Y end))(products(P, finite(Am))), S = E * E, S2 = 1 - W * W / Mz / Mz, G = Al / 4 / ?PI / S2, Le = -1.0, Lf = 2.0 * I, De = 2 * S2, Df = -2 * Q * S2,
        Ll = sc(1 / Le / Lf, maps:get(ll, F)), Rho = add({1 - Dr, 0.0}, sc(G, Ll)),
        Chi = dv({math:sqrt(2) * Gf * Mz * Mz * S / (4 * ?PI * Al), 0.0}, {S - Mz * Mz, Gz / Mz * S}), X = mul(Chi, Rho),
        % couplings times kappa = 1 + G (F - F_LL)
        K = fun(Cp, Other, N) -> add({Cp, 0.0}, sc(G, sub(sc(1 / Other, maps:get(N, F)), sc(Cp, Ll)))) end,
        Zll = {Le * Lf, 0.0}, Zql = sc(Lf, K(De, Lf, ql)), Zlq = sc(Le, K(Df, Le, lq)), Zqq = K(De * Df, 1.0, qq), Ph = sc(-Q, A), V = fun(L) -> add(Ph, mul(X, sum(L))) end,
        D = fun(L) -> mul(X, sc(G, sum([maps:get(N, F) || N <- L]))) end,
        As = [[V([Zll, Zql, Zlq, Zqq]), V([Zlq, Zqq]), D([ld, qd])], [V([Zql, Zqq]), V([Zqq]), D([qd])]],
        #{nc := Nc, conversion := Pb} = P, M = Mf * Mf, B = math:sqrt(1 - 4 * M / S), Pb * ?PI * Al * Al / S / S / S * B * Nc / 2 * spins(S, M, M - S / 2 * (1 - B * C), As, As)
    end).

%% alpha(s) / alpha for a real part X: imaginary part of the light fermions, and twice that of the top quark, which the paper's numbers contain
-spec running(float(), float()) -> complex().
running(E, X) -> {X, -1 / 137.036 / 3 * X * X * (20 / 3 + 2 * 4 / 3 * velocity(E * E, 173.8 * 173.8))}.
velocity(S, M) -> if S > 4 * M -> B = math:sqrt(1 - 4 * M / S), B * (3 - B * B) / 2; true -> 0.0 end.

%%% The amplitude

at({Base, Boxes}, C) -> [[pad(X, {0.0, Y}) || {X, Y} <- lists:zip(R, Q)] || {R, Q} <- lists:zip(Base, Boxes(C))].

%% {angle-independent part, function of cos for the boxes}
base(#{mw := W, rs := E, q := Q, i3 := I, mf := Mf, mp := Mp, me := Me, la := La0, parts := Parts} = P) ->
    is_number(E) andalso E > 2 * Mf orelse error({?MODULE, {below_threshold, E}}), lists:member(E, [maps:get(mz, P)]) andalso error({?MODULE, on_resonance}),
    #{sw := Sw, cw := Cw, z := Z, h := H, fermions := Fs} = Mo = pq_ew:model(P), S2 = Sw * Sw, C2 = Cw * Cw, X = fun pq_top_weak:exact/1,
    S = E * E / W / W, T0 = Mf * Mf / W / W, Tx = X(T0), Tp = X(Mp * Mp / W / W), Tpf = Mp * Mp / W / W, La = La0 * La0 / W / W, Me2 = Me * Me / W / W,
    On = fun(K, V) -> case lists:member(K, Parts) of true -> V; false -> ?NONE end end, Su = fun(L) -> lists:foldl(fun pq_ee_vertex:pad/2, ?NONE, L) end,
    G = fun(Qf, If) -> (If - S2 * Qf) / (Sw * Cw) end, Gr = fun(Qf) -> -Sw / Cw * Qf end,
    {{Saa, Saz, Szz}, {Cze, Czz, Cds}} = case lists:member(self, Parts) of true -> self_energies(S, Mo, Fs, {S2, C2, Z, H}, {G, Gr}, lists:member(vac, Parts)); false -> {{?NONE, ?NONE, ?NONE}, {?NONE, ?NONE, ?NONE}} end,
    % the counterterm of the mixing angle in the couplings
    Cg = fun(Qf, If, l) -> psc(-Sw / Cw * Qf / C2 + If / (Sw * Cw) * (S2 - C2) / C2, Cds); (Qf, _, r) -> psc(-Sw / Cw * Qf / C2, Cds) end,
    {Fz, Fw, Fb} = light(S, Z), Dze = {-1.0, {math:log(Z) + 0.5, 0.0}}, Dwe = {-1.0, {0.5, 0.0}},
    Le = math:log(S / Me2), Lc = {Le, -?PI}, Qe = On(eeqed, {0.0, sum([sc(-1.0, mul(Lc, Lc)), sc(3.0, Lc), {-4 + ?PI * ?PI / 3, 0.0}, sc(-2 * math:log(Me2 / La), sub(Lc, {1.0, 0.0}))])}),
    % the electron's vertices with a Z boson and with a photon, and its coupling
    Electron = fun(He) ->
        Gl = case He of l -> G(-1.0, -0.5); r -> Gr(-1.0) end, Nz = On(weak, psc(Gl * Gl, pad(Fz, Dze))),
        {Wz, Wa} = case He of
            l -> {On(weak, Su([psc(G(0, 0.5) / (2 * S2), Fw), psc(Gl / (2 * S2), Dwe), psc(-0.5 / S2 * Cw / Sw, Fb)])), On(weak, Su([psc(1 / (2 * S2), Dwe), psc(0.5 / S2, Fb)]))};
            r -> {?NONE, ?NONE}
        end,
        {Su([psc(Gl, Nz), psc(Gl, Qe), Wz, Cg(-1.0, -0.5, He)]), Su([Nz, Qe, Wa]), Gl}
    end,
    Par = #{s => X(S), t => Tx, tp => Tp, q => Q, i3 => I, model => Mo, la => La, zx => X(Z), hx => X(H), cl => [K || {K, Pt} <- [{ph, ffqed}, {z, weak}, {h, weak}, {w, weak}], lists:member(Pt, Parts)]},
    {Fl, Fr, Fp} = fields(Tx, Tp, Q, I, Mo, La), Field = fun(F) -> pad(On(weak, F), On(ffqed, Fp)) end,
    Vertex = fun(V) ->
        {L1, R1, D1, D2} = pq_ee_vertex:sum4([Y || {_, Y} <- pq_ee_vertex:vertex(V, Par)]), {Gl, Gq} = pq_ee_vertex:couplings(V, Q, I, Mo), Ct = fun(A) -> case V of z -> Cg(Q, I, A); a -> ?NONE end end,
        [Su([L1, psc(Gl, Field(Fl)), Ct(l)]), Su([R1, psc(Gq, Field(Fr)), Ct(r)]), D1, D2]
    end,
    Va = Vertex(a), Vz = Vertex(z), Gs = [G(Q, I), Gr(Q), 0.0, 0.0], Qs = [Q, Q, 0.0, 0.0],
    Base = [begin
                {Ez, Ea, Gl} = Electron(He),
                [pad(psc(1 / S, Su([psc(-Qq, Su([Cze, psc(-1 / S, Saa)])), Ya, psc(-Qq, Ea)])),
                     psc(1 / (S - Z), Su([psc(Gq * Gl, Su([Czz, psc(-1 / (S - Z), Szz)])), psc(Gl, Yz), psc(Gq, Ez), psc((Qq * Gl - Gq) / S, Saz)])))
                 || {Gq, Qq, Ya, Yz} <- lists:zipwith3(fun(A, {B, C}, D) -> {A, B, C, D} end, Gs, lists:zip(Qs, Va), Vz)]
            end || He <- [l, r]],
    Ge = [G(-1.0, -0.5), Gr(-1.0)], Zc = {G(Q, I), Gr(Q)}, One = {1.0, 1.0}, B = math:sqrt(1 - 4 * T0 / S), Has = fun(K) -> lists:member(K, Parts) end,
    Tri = case Has(za) of true -> pq_ee_box:z_triangles(S, T0, Me2, Z); false -> none end,
    {Base, fun(Cs) ->
        T = T0 - S / 2 * (1 - B * Cs), U = 2 * T0 - S - T, Kinds = [{direct, T}, {crossed, U}], Box = fun(K, Ma, Mb, Mi, Sf, Cp) -> [Y || {_, Y} <- pq_ee_box:box(K, S, T, #{t => T0, ma => Ma, mb => Mb, mi => Mi}, Sf, Cp)] end,
        % the two W bosons couple to left-handed fermions alone
        Ws = case Has(ww) of true -> {K, V} = if I > 0 -> {crossed, U}; true -> {direct, T} end, [L, _] = Box(K, 1.0, 1.0, Tpf, pq_ee_box:heavy(S, V, T0, 1.0, Tpf), {{1.0, 0}, {1.0, 0}}), [[{1 / (4 * S2 * S2), L}], []]; false -> [[], []] end,
        Zs = [Box(K, Z, Z, T0, pq_ee_box:heavy(S, V, T0, Z, T0), {Zc, Zc}) || Has(zz), {K, V} <- Kinds],
        As = [Box(K, 0.0, 0.0, T0, pq_ee_box:photons(S, V, T0, Me2, La), {One, One}) || Has(aa), {K, V} <- Kinds],
        Ms = lists:append([[Box(K, 0.0, Z, T0, pq_ee_box:photon_z(az, Tri, S, V, T0, {Me2, La}, Z), {One, Zc}), Box(K, Z, 0.0, T0, pq_ee_box:photon_z(za, Tri, S, V, T0, {Me2, La}, Z), {Zc, One})] || Has(za), {K, V} <- Kinds]),
        [begin
             Gl = lists:nth(He, Ge), All = [{Gl * Gl, lists:nth(He, Y)} || Y <- Zs] ++ lists:nth(He, Ws) ++ [{Q * Q, lists:nth(He, Y)} || Y <- As] ++ [{-Q * Gl, lists:nth(He, Y)} || Y <- Ms],
             [sum([sc(F, lists:nth(J, Y)) || {F, Y} <- All]) || J <- [1, 2, 3, 4]]
         end || He <- [1, 2]]
    end}.

%% on-shell field constants of f times its couplings' chirality: weak left, weak right, photon
fields(T, Tp, Q, I, #{sw := Sw, cw := C, z := Z, h := H}, La) ->
    Fl = fun pq_cc_oneloop:fl/1, G = (I - Sw * Sw * Q) / (Sw * C), R = -Sw / C * Q, M = Fl(T), Y = M / (4 * Sw * Sw), Yp = Fl(Tp) / (2 * Sw * Sw),
    A = fun(L) -> {lists:sum([P || {P, _} <- L]), lists:sum([F || {_, F} <- L])} end, S = fun(K, {P, F}) -> {K * P, K * F} end, V = fun(K, F, Ct) -> S(K, A([S(2, F), {0.0, float(Ct)}])) end,
    Lf = fun(B, Ct) -> A([V(G * G, B(T, Z), Ct), S(Y, A([B(T, Z), B(T, H)])), V(1 / (2 * Sw * Sw), B(Tp, 1), Ct), S(Yp, B(Tp, 1))]) end,
    Rf = fun(B, Ct) -> A([V(R * R, B(T, Z), Ct), S(Y, A([B(T, Z), B(T, H)])), S(2 * Y, B(Tp, 1))]) end,
    [B1, D1, D0] = [fun(X, W) -> pq_cc_oneloop:F(T, X, W) end || F <- [b1, db1, db0]],
    Com = S(M, A([Lf(D1, 0), Rf(D1, 0), S(2, A([S(4 * G * R, D0(T, Z)), S(Y, D0(T, Z)), S(-Y, D0(T, H)), S(Yp, D0(Tp, 1))]))])),
    [{Lp, Lv}, {Rp, Rv}] = [A([X(B1, 1), Com]) || X <- [Lf, Rf]],
    {{Lp, {Lv, 0.0}}, {Rp, {Rv, 0.0}}, {-Q * Q, {-Q * Q * (4 - math:log(M) + 2 * math:log(La / M)), 0.0}}}.

%% self-energies above threshold and counterterms. The fermions' share in the photon's self-energy is counted with the part vac only; in the
%% improved Born approximation it belongs to alpha(s). The fermions' imaginary part in the Z's self-energy, its width, is left out.
self_energies(S, Mo, Fs, {S2, C2, Z, H}, {G, Gr}, Vac) ->
    #{ze := {ZeP, Ze}, s := {DsP, Ds}, mz := {DzP, Dz}} = pq_ew:counterterms(Mo), M0 = if Vac -> Mo; true -> Mo#{fermions => []} end, Sc = math:sqrt(S2 * C2), Cut = fun pq_ee_int:cut/3,
    {V1, V2} = pq_ew:vacuum_polarisation(Mo), {W1, W2} = pq_ew:vacuum_polarisation(M0), {AaP, Aa} = pq_ew:self_energy(aa, S, M0), {AzP, Az} = pq_ew:self_energy(az, S, Mo), {ZzP, Zz} = pq_ew:self_energy(zz, S, Mo), Iw = Cut(S, 1.0, 1.0),
    Iaz = ((9 * C2 + 0.5) * S + 12 * C2 + 4) / (3 * Sc) * Iw - ?PI * S * lists:sum([2 / 3 * N * Qf * (G(Qf, If) + Gr(Qf)) * velocity(S, M) || {N, Qf, If, M} <- Fs]),
    Izz = -(((18 * C2 * C2 + 2 * C2 - 0.5) * S + 24 * C2 * C2 + 16 * C2 - 10) / (6 * S2 * C2) * Iw + (2 * H - 10 * Z - S - (Z - H) * (Z - H) / S) / (12 * S2 * C2) * Cut(S, Z, H)),
    {{{AaP, {Aa, -(3 * S + 4) * Iw + if Vac -> ?PI * S * lists:sum([4 / 3 * N * Qf * Qf * velocity(S, M) || {N, Qf, _, M} <- Fs]); true -> 0.0 end}}, {AzP, {Az, Iaz}}, {ZzP - Z * DzP, {Zz - Z * Dz, Izz}}}, {{2 * ZeP - V1 + W1, {2 * Ze - V2 + W2, 0.0}}, {2 * ZeP, {2 * Ze, 0.0}}, {DsP, {Ds, 0.0}}}}.

%% massless vertices with a Z boson, with a W boson between the fermions, and with two W bosons
light(S, Z) ->
    X = fun pq_top_weak:exact/1, {{RzP, Rz}, _} = pq_cc_oneloop:light_triangles(X(S), X(Z), 0), {{RwP, Rw}, {BwP, Bw}} = pq_cc_oneloop:light_triangles(X(S), 1, 0), Wv = 1 / S,
    Im = fun(M) -> V = M / S, -?PI * (3 + 2 * V - 2 * (1 + V) * (1 + V) * math:log(1 + 1 / V)) end,
    Ib = if S > 4 -> Bt = math:sqrt(1 - 4 * Wv), -(2 * Wv + 1) * ?PI * Bt - 4 * Wv * (Wv + 2) * ?PI * math:log((1 + Bt) / (1 - Bt)); true -> 0.0 end,
    {{RzP, {Rz, Im(Z)}}, {RwP, {Rw, Im(1.0)}}, {BwP, {Bw, Ib}}}.
