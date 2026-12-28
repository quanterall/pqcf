%% One-loop vertices V -> f fbar of a photon or a Z boson with all masses, 't Hooft-Feynman gauge, in units of the W's mass and alpha / (4 pi).
%%
%%   Gamma^mu = gamma^mu (L PL + R PR) + D^mu / m (DL PL + DR PR),  D = p1 - p2,  terms with q^mu dropped; every number is {pole, {re, im}}.
%%
%% Every diagram is projected with traces in d dimensions, which pq_ibp reduces to scalar integrals at the given rational kinematics.
%% In the traces gamma_5 anticommutes; terms with an epsilon tensor vanish for two independent momenta. Clusters: ph photon, z Z boson and
%% its Goldstone boson, h Higgs boson, w W boson and its Goldstone boson. DL = DR, and charge conservation at q^2 = 0, are the tests.
-module(pq_ee_vertex).
-export([vertex/2, couplings/4, sum4/1, pad/2, psc/2, solve/2]).
-define(X,pq_cc_oneloop).
%% couplings i e gamma (gL PL + gR PR)
couplings(a, Q, _, _) -> {-Q, -Q}; couplings(z, Q, I, #{sw := S, cw := C}) -> {(I - S * S * Q) / (S * C), -S / C * Q}.
%% Ps: #{s, t (outer mass^2, exact), tp (partner's mass^2, exact), q, i3, model, cl (list of clusters)}
%% returns [{Cluster, {L,R,DL,DR}}]
vertex(V, #{s := S, t := T, tp := Tp, q := Q, i3 := I, model := #{sw := Sw, cw := Cw} = Mo, la := La, zx := Zm, hx := Hm} = P) ->
    M = math:sqrt(fl(T)), Mb = math:sqrt(fl(Tp)), Qp = Q - 2 * I,
    G = {couplings(V, Q, I, Mo), couplings(V, Qp, -I, Mo)}, {Gt, Gb} = G, W = 1 / (math:sqrt(2) * Sw),
    % scalars: {CL, CR} at the vertex that ends the line of the outgoing f, and at the one where the antifermion enters
    Hh = {-M / (2 * Sw), -M / (2 * Sw)},
    % chi: i C with C = i/(2 s) 2 I m gamma5-like; the product of two is real: put the i's into the sign
    {P1, P2} = if I > 0 -> {{W * M, -W * Mb}, {-W * Mb, W * M}}; true -> {{-W * M, W * Mb}, {W * Mb, -W * M}} end,
    VWW = case V of a -> 1.0; z -> -Cw / Sw end, VPP = case V of a -> -1.0; z -> (Cw * Cw - Sw * Sw) / (2 * Sw * Cw) end, VWP = case V of a -> -1.0; z -> -Sw / Cw end,
    Sg = 2 * I,   % for I = -1/2 the roles of W+ and W- are exchanged
    Zz = couplings(z, Q, I, Mo),
    Cl = #{ph => [fun() -> t1v({Gt, {-Q, -Q}, {-Q, -Q}}, {{1, 10000000000}, T}, M, {S, T}, {ph, La}) end],
        z => [fun() -> t1v({Gt, Zz, Zz}, {Zm, T}, M, {S, T}, x) end, fun() -> t1s({Gt, chi(M, I, Sw), chi(M, I, Sw)}, 1.0, {Zm, T}, M, {S, T}) end],
        h => [fun() -> t1s({Gt, Hh, Hh}, 1.0, {Hm, T}, M, {S, T}) end | if V =:= z ->
                        % Z Z H: Z enters at the outgoing f, H at the other end, and the reverse;  chi H
                        [fun() -> t2vs(Zz, Hh, 1 / (Cw * Cw * Sw), {T, Zm, Hm}, M, {S, T}) end, fun() -> t2sv(Hh, Zz, 1 / (Cw * Cw * Sw), {T, Hm, Zm}, M, {S, T}) end,
                            % C(chi, H) = - i / (2 c s) (k_chi - k_H); chi = i chi'
                            fun() -> t2ss(chi(M, I, Sw), Hh, -1 / (2 * Cw * Sw), {T, Zm, Hm}, M, {S, T}) end, fun() -> t2ss(Hh, chi(M, I, Sw), 1 / (2 * Cw * Sw), {T, Hm, Zm}, M, {S, T}) end]; true -> [] end],
        w => [fun() -> t1v({Gb, {W, 0}, {W, 0}}, {1, Tp}, Mb, {S, T}, x) end, fun() -> t1s({Gb, P1, P2}, 1.0, {1, Tp}, Mb, {S, T}) end,
                        fun() -> t2vv({W, 0}, {W, 0}, Sg * VWW, {Tp, 1, 1}, Mb, {S, T}) end, fun() -> t2ss(P1, P2, -Sg * VPP, {Tp, 1, 1}, Mb, {S, T}) end,
                        fun() -> t2vs({W, 0}, P2, VWP, {Tp, 1, 1}, Mb, {S, T}) end, fun() -> t2sv(P1, {W, 0}, VWP, {Tp, 1, 1}, Mb, {S, T}) end]},
    [{K, sum4([F() || F <- maps:get(K, Cl)])} || K <- maps:get(cl, P, [ph, z, h, w])].
%% chi: {CL, CR} = i 2 I m / (2 s) {1, -1}; the factor i of both vertices gives -1, absorbed as {CL, CR} -> real with CL CR' products negated below
chi(M, I, Sw) -> {chi, 2 * I * M / (2 * Sw), -2 * I * M / (2 * Sw)}.
fl(X) -> ?X:fl(X).
sum4(L) -> lists:foldl(fun(A, B) -> list_to_tuple([pad(X, Y) || {X, Y} <- lists:zip(tuple_to_list(A), tuple_to_list(B))]) end, z4(), L).
z4() -> {z2(), z2(), z2(), z2()}.
z2() -> {0.0, {0.0, 0.0}}.
pad({A, X}, {B, Y}) -> {A + B, pq_ee_int:add(X, Y)}.
psc(C, {A, X}) -> {C * A, pq_ee_int:sc(C, X)}.
%% factors of i: a chi pair gives (i)(i) = -1; one chi with the chi-H-Z vertex's -i gives +1
i2({chi, A, B}, {chi, C, D}) -> {-1.0, {A, B}, {C, D}}; i2({chi, A, B}, Y) -> {1.0, {A, B}, Y}; i2(X, {chi, A, B}) -> {1.0, X, {A, B}}; i2(X, Y) -> {1.0, X, Y}.
%% boson between the fermions: lines k (boson), k + p1, k - p2 (fermions of mass Mi)
t1v({G, G1, G2}, {Mb2, Mf2}, Mi, K, Ph) -> form(K, 1.0, {Mb2, Mf2, Mf2}, {1, -1}, [[{idx, al}, {cp, G1}, {num, f1, Mi}, {idx, mu}, {cp, G}, {num, f2, Mi}, {idx, al}, {cp, G2}]], [[]], Ph).
t1s({G, A, B}, Sg, {Mb2, Mf2}, Mi, K) -> {J, G1, G2} = i2(A, B), form(K, -Sg * J, {Mb2, Mf2, Mf2}, {1, -1}, [[{cp, G1}, {num, f1, Mi}, {idx, mu}, {cp, G}, {num, f2, Mi}, {cp, G2}]], [[]], x).
%% two bosons: lines k (fermion, mass^2 Mf2), k - p1 (boson 1 at the outgoing f), k + p2 (boson 2)
%% all incoming at the boson vertex: q (mu), W+ = -(k + p2) (al, at the antifermion's end), W- = k - p1 (be, at the outgoing end)
t2vv(G1, G2, C, {Mf2, M1, M2}, Mi, K) ->
    Fs = [[{g, mu, al}, {v, qp, be}], [{g, al, be}, {v, pm, mu}], [{g, be, mu}, {v, mq, al}]],
    form(K, -C, {Mf2, M1, M2}, {-1, 1}, [[{idx, be}, {cp, G1}, {num, k, Mi}, {idx, al}, {cp, G2}]], Fs, x).
t2vs(G1, G2, C, {Mf2, M1, M2}, Mi, K) -> form(K, C, {Mf2, M1, M2}, {-1, 1}, [[{idx, mu}, {cp, G1}, {num, k, Mi}, {cp, G2}]], [[]], x).
t2sv(G1, G2, C, {Mf2, M1, M2}, Mi, K) -> form(K, C, {Mf2, M1, M2}, {-1, 1}, [[{cp, G1}, {num, k, Mi}, {idx, mu}, {cp, G2}]], [[]], x).
%% vertex C (k1 - k2)^mu with k1 = k - p1 (boson 1), k2 = - k - p2 (boson 2): 2 k - p1 + p2
t2ss(A, B, C, {Mf2, M1, M2}, Mi, K) -> {_, G1, G2} = i2(A, B), form(K, -C, {Mf2, M1, M2}, {-1, 1}, [[{cp, G1}, {num, k, Mi}, {cp, G2}]], [[{v, ss, mu}]], x).

%% projections with Y1 = gamma_nu - q-slash q_nu / s (both chiralities), Y2 = D_nu / m
form({S, T}, Sign, Ms = {M1, M2, M3}, {A1, A2}, Strs, Fss, Ph) ->
    M = math:sqrt(fl(T)), S0 = fl(S),
    Fam = pq_ibp_family:new(#{loops => [k], ext => [p1, p2], vars => [d], props => [{1, [{1, k}], ast(M1)}, {1, [{1, k}, {A1, p1}], ast(M2)}, {1, [{1, k}, {A2, p2}], ast(M3)}],
            kin => #{{p1, p1} => ast(T), {p2, p2} => ast(T), {p1, p2} => ast(?X:half(?X:minus(S, ?X:plus(T, T))))}}),
    Mom = fun(X) -> maps:get(X, #{p1 => [{1, p1}], p2 => [{1, p2}], k => [{1, k}], f1 => [{1, k}, {1, p1}], f2 => [{1, k}, {-1, p2}], q => [{1, p1}, {1, p2}], dd => [{1, p1}, {-1, p2}],
            qp => [{1, p1}, {2, p2}, {1, k}], pm => [{-2, k}, {1, p1}, {-1, p2}], mq => [{1, k}, {-2, p1}, {-1, p2}], ss => [{2, k}, {-1, p1}, {1, p2}]}) end,
    Inv = {T, T, S},
    %% test structures: {factor, factors, string, chirality projector}
    Ys = [{Pr, L} || Pr <- [l, r], L <- [[{1.0, [], [{idx, mu}]}, {-1 / S0, [{v, q, mu}], [{vec, q}]}], [{1 / M, [{v, dd, mu}], []}]]],
    Tree = [{1.0, [], [{idx, mu}, {cp, {1.0, 0.0}}]}, {1.0, [], [{idx, mu}, {cp, {0.0, 1.0}}]}, {1 / M, [{v, dd, mu}], [{cp, {1.0, 0.0}}]}, {1 / M, [{v, dd, mu}], [{cp, {0.0, 1.0}}]}],
    Tr = fun(Pr, Cy, Fy, Sy, Cx, Fx, Sx) ->   % [{Float, Fs, gammas}]
            lists:append([walk([{num, p1, M} | Sx] ++ [{num, p2, -M}] ++ [{cp, case Pr of l -> {1.0, 0.0}; r -> {0.0, 1.0} end}] ++ Sy, H, H, 1.0, [], Cy * Cx, Fy ++ Fx) || H <- [l, r]]) end,
    Ev2 = fun(Terms, Loop) ->
            G = maps:groups_from_list(fun({_, F, St}) -> {F, St} end, fun({C, _, _}) -> C end, Terms),
            lists:append([?X:expand(Fam, Mom, if Loop -> {1, 1, 1}; true -> {0, 0, 0} end, ast(lists:sum(Cs) / 2), F, St) || {{F, St}, Cs} <- maps:to_list(G), lists:sum(Cs) /= 0.0]) end,
    Mat = [[begin {A, B} = ser(Ev2(lists:append([Tr(Pr, Cy, Fy, Sy, Cx, Fx, Sx) || {Cy, Fy, Sy} <- Y]), false)), {A, B} end || {Cx, Fx, Sx} <- Tree] || {Pr, Y} <- Ys],
    Rhs = [begin Tm = lists:append([Tr(Pr, Cy, Fy, Sy, Sign, Fx, Sx) || {Cy, Fy, Sy} <- Y, Sx <- Strs, Fx <- Fss]), ev(Fam, Ev2(Tm, true), Ms, Inv, Ph) end || {Pr, Y} <- Ys],
    M0 = [[A || {A, _} <- R] || R <- Mat], M1x = [[B || {_, B} <- R] || R <- Mat],
    Pole = solve(M0, [P || {P, _} <- Rhs]),
    Fr = solve(M0, [R - dot(Mr, Pole) || {{_, {R, _}}, Mr} <- lists:zip(Rhs, M1x)]), Fi = solve(M0, [I || {_, {_, I}} <- Rhs]),
    list_to_tuple([{P, {R, I}} || {P, R, I} <- lists:zip3(Pole, Fr, Fi)]).
ast(X) -> ?X:ast(X).
dot(A, B) -> lists:sum([X * Y || {X, Y} <- lists:zip(A, B)]).
%% trace with chirality projectors: H = chirality of the current position, flips at every gamma; back to H0 at the end
walk([], H, H0, C, St, X, F) -> if H =:= H0, C /= 0.0 -> [{C * X, F, lists:reverse(St)}]; true -> [] end;
walk([{cp, {A, B}} | R], H, H0, C, St, X, F) -> G = if H =:= l -> A; true -> B end, if G == 0 -> []; true -> walk(R, H, H0, C * G, St, X, F) end;
walk([{num, P, M} | R], H, H0, C, St, X, F) -> walk([{vec, P} | R], H, H0, C, St, X, F) ++ if M == 0 -> []; true -> walk(R, H, H0, C * M, St, X, F) end;
walk([G | R], H, H0, C, St, X, F) -> walk(R, fl1(H), H0, C, [G | St], X, F).
fl1(l) -> r; fl1(r) -> l.
%% a sum without integrals: value and slope at d = 4
ser([]) -> {0.0, 0.0};
ser(L) -> {C0, C1} = ?X:series({add, [X || {_, X} <- L]}, 1), {fl(C0), fl(C1)}.
ev(Fam, Sum, Ms, Inv, Ph) ->
    L = maps:to_list(maps:map(fun(_, X) -> {add, X} end, maps:groups_from_list(fun({I, _}) -> I end, fun({_, C}) -> C end, [X || {I, _} = X <- Sum, not pq_ibp_family:zero(Fam, I)]))),
    {ok, Red, _} = case L of [] -> {ok, [], #{}}; _ -> pq_ibp:reduce_sum(Fam, L, #{}) end,
    lists:foldl(fun({I, {N, D}}, Acc) -> {C0, C1} = ?X:series(N, D), {Mp, Mf} = mast([J || J <- [1, 2, 3], element(J, I) =:= 1], Ms, Inv, Ph),
            pad(Acc, {fl(C0) * Mp, pq_ee_int:add(pq_ee_int:sc(fl(C0), Mf), {fl(C1) * Mp, 0.0})}) end, z2(), Red).
mast(L, Ms, Inv, Ph) -> K = {vt, L, Ms, Inv, Ph}, case erlang:get(K) of undefined -> V = mast1(L, Ms, Inv, Ph), put(K, V), V; V -> V end.
mast1([I], Ms, _, _) -> M = fl(element(I, Ms)), {M, {M * (1 - math:log(M)), 0.0}};
mast1([1, J], Ms, {T1, T2, _}, _) -> pq_ee_int:b0(element(J - 1, {T1, T2}), element(1, Ms), element(J, Ms));
mast1([2, 3], {_, A, B}, {_, _, S}, _) -> pq_ee_int:b0(S, A, B);
mast1([1, 2, 3], _, {T, _, S}, {ph, La}) -> {0.0, pq_ee_int:ir(fl(T), fl(S), La)};
mast1([1, 2, 3], {M1, M2, M3}, {T, _, S}, _) ->
    {0.0, if M2 =:= M3 -> pq_ee_int:c0s(fl(T), fl(S), fl(M2), fl(M1)); true -> pq_ee_int:c0([T, S, T, M1, M2, M3], 40) end}.
%% real linear system
solve(M, Y) ->
    A = [R ++ [B] || {R, B} <- lists:zip(M, Y)], gauss(A, length(M), 1).
gauss(A, N, K) when K > N -> [lists:last(R) || R <- A];
gauss(A, N, K) -> {Up, Dn} = lists:split(K - 1, A), [Pv | Rest] = lists:sort(fun(X, Y) -> abs(lists:nth(K, X)) >= abs(lists:nth(K, Y)) end, Dn),
    D = lists:nth(K, Pv), P1 = [X / D || X <- Pv], E = fun(R) -> F = lists:nth(K, R), [X - F * Y || {X, Y} <- lists:zip(R, P1)] end,
    gauss([E(R) || R <- Up] ++ [P1] ++ [E(R) || R <- Rest], N, K + 1).
