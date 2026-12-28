%% One-loop electroweak corrections to charged-current processes of a top quark, a massless b quark and two light fermions, in the 't Hooft-
%% Feynman gauge and on-shell scheme: the vertex t b W, the vertex of the light pair, the W's self-energy and the boxes with a photon or Z.
%%
%% Every diagram times the lowest order is a trace in d dimensions (pq_dirac), which pq_ibp reduces to scalar integrals at the given
%% rational kinematics: d is the only symbol, d = 4 - 2 e. The integrals are pq_oneloop's and pq_triangle's. All values are {pole, finite part}, the
%% factor alpha / (4 pi) taken out, the scale and the mass unit the W's mass. A photon has the mass^2 la, the light fermions and the b quark
%% masses that only regulate the photon's collinear logarithms: they are kept in the denominators, not in the traces.
%%
%% The vertex is f1 gamma^mu PL + (f2 pt^mu + f3 q^mu) / mt PR; f3 vanishes between light fermions or for a W on its shell, but has to be
%% projected out.
%%
%% The boxes: both chains are left-handed, and a Fierz transformation of the lowest order's conjugate leaves one trace; its part with
%% gamma_5 has only three independent momenta and drops out.
-module(pq_cc_oneloop).
-export([top_vertex/3, light_vertex/3, field/5, w_field/2, by_virtuality/3, two_light_pairs/2, light_triangles/3, photon_boxes/3, z_boxes/3, pair_box/4]).
%% exact rationals and the reduction of a trace, for modules with other diagrams
-export([q/1, fl/1, ast/1, plus/2, minus/2, half/1, expand/6, series/2, b1/3, db1/3, db0/3]).

-type pair() :: {float(), float()}.
-type num() :: number() | {integer(), pos_integer()}.
%% t: mt^2; qu, qd: the charges of the light pair; la: photon mass^2; mb, ml: regulating masses^2 of the b quark and the light fermions
%% qt, qb: the charges of the first line in the boxes, those of top and bottom if left out
-type par() :: #{qt => number(), qb => number(), t := num(), qu := number(), qd := number(), la := num(), mb := num(), ml := num(), model := pq_ew:model()}.
-export_type([par/0]).

-define(PI, 3.141592653589793).
-define(QT, (2 / 3)).
-define(QB, (-1 / 3)).

%%% Everything that depends on the virtuality S of the W only, relative to the lowest order's square integrated over the pair's angles

%% or, with {angle, U}, at one angle, U = (pt - pu)^2: production by exchange of the W, where S and the angle are not independent
-spec by_virtuality(num(), par(), off_shell | {angle, num()}) -> pair().
by_virtuality(S, #{t := T, qu := Qu, qd := Qd, la := La, mb := Mb, ml := Ml, model := Mo} = Par, Angle) ->
    {F1, F2} = top_vertex(S, Par, all), [S0, T0] = [fl(X) || X <- [S, T]], X = (T0 - S0) / 2, Y = (T0 + S0) / 2,
    % f2's interference: U / (2 (S + U)) of the lowest order at one angle
    R = case Angle of off_shell -> (4 * Y * X / S0 - 4 * X) / (8 * X + 4 * (2 * X * Y / S0 - X)); {angle, U} -> fl(U) / (2 * (S0 + fl(U))) end, #{ze := Ze, s := Ds} = pq_ew:counterterms(Mo),
    Z = sum([scale(0.5, field(A, Q, I, P, {La, Mo})) || {A, Q, I, P} <- [{T, ?QT, 0.5, 0}, {Mb, ?QB, -0.5, T}, {Ml, Qu, 0.5, 0}, {Ml, Qd, -0.5, 0}]]),
    % the fields of the W cancel between propagator and vertices
    W = scale(-1 / (S0 - 1), sub(pq_ew:self_energy(ww, S0, Mo), pq_ew:self_energy(ww, 1.0, Mo))),
    scale(2, sum([F1, scale(R, F2), light_vertex(S, Par, all), scale(2, Ze), scale(-2, Ds), Z, W])).

%% the same for a first line without a heavy quark, of charges qt and qb, and mass^2 ml like the second
-spec two_light_pairs(num(), par()) -> pair().
two_light_pairs(S, #{qt := Qt, qb := Qb, qu := Qu, qd := Qd, la := La, ml := Ml, model := Mo} = Par) ->
    S0 = fl(S), #{ze := Ze, s := Ds} = pq_ew:counterterms(Mo), Z = sum([scale(0.5, field(Ml, Q, I, 0, {La, Mo})) || {Q, I} <- [{Qt, 0.5}, {Qb, -0.5}, {Qu, 0.5}, {Qd, -0.5}]]),
    W = scale(-1 / (S0 - 1), sub(pq_ew:self_energy(ww, S0, Mo), pq_ew:self_energy(ww, 1.0, Mo))),
    scale(2, sum([light_vertex(S, Par#{qu := Qt, qd := Qb}, all), light_vertex(S, Par, all), scale(2, Ze), scale(-2, Ds), Z, W])).

%%% Vertices

%% {f1, f2}
-spec top_vertex(num(), par(), all) -> {pair(), pair()}.
top_vertex(S, #{t := T, la := La, mb := Mb, model := #{sw := Sw, cw := C, z := Z, h := H}}, all) ->
    {Tl, Tr} = {(0.5 - Sw * Sw * ?QT) / (Sw * C), -Sw / C * ?QT}, Bl = (-0.5 - Sw * Sw * ?QB) / (Sw * C), Zero = {S, T, 0}, Ph = {S, T, Mb}, M2 = fl(T),
    V = fun(K, Type, Ms, L) -> form(K, integral(Type, K, Ms, [p1, p2, p3], [{X, Fs, Str} || {X, Fs, Str} <- L, X /= 0])) end,
    % a boson between t and b; strings with an even number of gamma matrices carry a factor mt, their coefficient is mt times theirs
    A = fun(M, K = {_, _, B}, L, R) -> V(K, a, {M, B, T}, [{L, [], [{idx, al}, {vec, kb}, {idx, mu}, {vec, kt}, {idx, al}]}, {R * M2, [], [{idx, al}, {vec, kb}, {idx, mu}, {idx, al}]}]) end,
    % a boson from t to the W, and from the W to b
    B = fun(M, K, L, R) -> V(K, b, {T, M, 1}, [{L, F, [{idx, al}, {vec, k}, {idx, be}]} || F <- three(lwb, wqb, qlb)] ++ [{R * M2, F, [{idx, al}, {idx, be}]} || F <- three(lwb, wqb, qlb)]) end,
    D = fun(M, K = {_, _, Mk}, L) -> V(K, c, {Mk, 1, M}, [{L, F, [{idx, be}, {vec, k}, {idx, al}]} || F <- three(lwc, wqc, qlc)]) end,
    % the same with the Goldstone boson in the place of the inner W
    Bg = fun(M, K, L, R) -> V(K, b, {T, M, 1}, [{R * M2, [], [{vec, k}, {idx, mu}]}, {L * M2, [], [{idx, mu}]}]) end,
    Dg = fun(M, K = {_, _, Mk}, L) -> V(K, c, {Mk, 1, M}, [{L * M2, [], [{idx, mu}, {vec, k}]}]) end,
    Hw = V(Zero, b, {T, H, 1}, [{M2, [], [{idx, mu}, {vec, k}]}, {M2, [], [{idx, mu}]}]),
    Sc = fun(M, Sg) -> V(Zero, b, {T, M, 1}, [{-M2, [{v, lwb, mu}], [{vec, k}]}, {-M2 * M2 * Sg, [{v, lwb, mu}], []}]) end,
    L = [{?QT * ?QB, A(La, Ph, 1, 1)}, {Bl, A(Z, Zero, Tl, Tr)}, {?QT, B(La, Ph, 1, 1)}, {C / Sw, B(Z, Zero, Tl, Tr)}, {?QB, D(La, Ph, 1)}, {C / Sw * Bl, D(Z, Zero, 1)},
         {?QT, Bg(La, Ph, 1, 1)}, {-Sw / C, Bg(Z, Zero, Tl, Tr)}, {?QB, Dg(La, Ph, 1)}, {-Sw / C * Bl, Dg(Z, Zero, 1)},
         {-1 / (2 * Sw * Sw), Hw}, {1 / (4 * Sw * Sw), Sc(H, 1)}, {1 / (4 * Sw * Sw), Sc(Z, -1)}],
    {sum([scale(X, F) || {X, {F, _}} <- L]), sum([scale(X, F) || {X, {_, F}} <- L])}.

%% f1 of the light pair
-spec light_vertex(num(), par(), all) -> pair().
light_vertex(S, #{qu := Qu, qd := Qd, la := La, ml := Ml, model := #{sw := Sw, cw := C, z := Z}}, all) ->
    Gu = (0.5 - Sw * Sw * Qu) / (Sw * C), Gd = (-0.5 - Sw * Sw * Qd) / (Sw * C), Zero = {S, 0, 0}, Ph = {S, Ml, Ml},
    V = fun(K = {S0, T, B}, Type, Ms, L) -> [{P, F}] = integral(Type, K, Ms, [light], L), X = 2 * (fl(T) + fl(B) - fl(S0)), {-P / (2 * X), -(P + F) / (2 * X)} end,
    A = fun(M, K = {_, T, B}) -> V(K, a, {M, B, T}, [{1, [], [{idx, al}, {vec, kb}, {idx, mu}, {vec, kt}, {idx, al}]}]) end,
    B = fun(M, K = {_, T, _}) -> V(K, b, {T, M, 1}, [{1, F, [{idx, al}, {vec, k}, {idx, be}]} || F <- three(lwb, wqb, qlb)]) end,
    D = fun(M, K = {_, _, Mk}) -> V(K, c, {Mk, 1, M}, [{1, F, [{idx, be}, {vec, k}, {idx, al}]} || F <- three(lwc, wqc, qlc)]) end,
    sum([scale(X, F()) || {X, F} <- [{Gu * Gd, fun() -> A(Z, Zero) end}, {C / Sw * Gu, fun() -> B(Z, Zero) end}, {C / Sw * Gd, fun() -> D(Z, Zero) end},
                                     {Qu * Qd, fun() -> A(La, Ph) end}, {Qu, fun() -> B(La, Ph) end}, {Qd, fun() -> D(La, Ph) end}], X /= 0]).

%% a boson of mass^2 M in the loop: the external boson at the fermions, of mass^2 Ml outside and in the loop, and for massless ones at two such bosons
-spec light_triangles(num(), num(), num()) -> {pair(), pair()}.
light_triangles(S, M, Ml) ->
    F = fun(Type, B, Ms, L) -> [{P, Q}] = integral(Type, {S, B, B}, Ms, [light], L), X = 2 * (2 * fl(B) - fl(S)), {-P / (2 * X), -(P + Q) / (2 * X)} end,
    {F(a, Ml, {M, Ml, Ml}, [{1, [], [{idx, al}, {vec, kb}, {idx, mu}, {vec, kt}, {idx, al}]}]),
     F(b, 0, {0, M, M}, [{1, Fs, [{idx, al}, {vec, k}, {idx, be}]} || Fs <- three(lwb, wqb, qlb)])}.

%% three W's or two and a neutral boson, momenta L (index al), W (be), Q (mu) all incoming
three(L, W, Q) -> [[{g, be, al}, {v, L, mu}], [{g, al, mu}, {v, W, be}], [{g, mu, be}, {v, Q, al}]].

%% y1 = (2 - d) f1 + f2 + f3, y2 = f1 + f2 + r f3, y3 = f1 + r f2 + s f3 from the projections on gamma_mu, pt_mu / mt, q_mu / mt
form({S0, T0, B0}, [{A, A0}, {B, B1}, {C, C0}]) ->
    [S, T, Mb] = [fl(X) || X <- [S0, T0, B0]], X = 2 * (T + Mb - S), R = (T + S - Mb) / 2 / T, M = [[-2.0, 1.0, 1.0], [1.0, 1.0, R], [1.0, R, S / T]],
    [P1, P2, _] = cramer(M, [A / X, B / X, C / X]), [F1, F2, _] = cramer(M, [A0 / X - 2 * P1, B1 / X, C0 / X]), {{P1, F1}, {P2, F2}}.
cramer(M, Y) -> D = det(M), [det([setelement(J, list_to_tuple(R), V) || {R, V} <- lists:zip(M, Y)]) / D || J <- [1, 2, 3]].
det(M) -> [{A, B, C}, {D, E, F}, {G, H, I}] = [if is_list(R) -> list_to_tuple(R); true -> R end || R <- M], A * (E * I - F * H) - B * (D * I - F * G) + C * (D * H - E * G).

%% the diagrams of type a: lines k, k + pb, k + pt; b, c: k, k - pt, k - pb. A string stands between pb-slash and the projector
integral(Type, {S, T, B}, {M1, M2, M3}, Projections, Terms) ->
    Ps = case Type of a -> [[{1, k}], [{1, k}, {1, pb}], [{1, k}, {1, pt}]]; _ -> [[{1, k}], [{1, k}, {-1, pt}], [{1, k}, {-1, pb}]] end,
    Fam = pq_ibp_family:new(#{loops => [k], ext => [pt, pb], vars => [d], props => [{1, P, ast(M)} || {P, M} <- lists:zip(Ps, [M1, M2, M3])],
                              kin => #{{pt, pt} => ast(T), {pb, pb} => ast(B), {pt, pb} => ast(half(minus(plus(T, B), S)))}}),
    {P12, P13} = case Type of a -> {B, T}; _ -> {T, B} end, Inv = #{{1, 2} => P12, {1, 3} => P13, {2, 3} => S},
    [begin
         Sum = [expand(Fam, fun momentum/1, {1, 1, 1}, scalar(C, W), Fs ++ F2, [{vec, pb} | Str] ++ End)
                || {C, Fs, Str} <- Terms, {W, End, F2} <- [projector(P, length(Str) rem 2, T)]],
         evaluate(Fam, lists:append(Sum), {M1, M2, M3}, Inv, none)
     end || P <- Projections].

%% {factor, end of the trace, further factors} for a string with an odd or even number of gamma matrices
projector(light, _, _) -> {one, [{vec, pt}, {idx, mu}], []};
projector(p1, 1, _) -> {one, [{vec, pt}, {idx, mu}], []};
projector(p1, 0, _) -> {one, [{idx, mu}], []};
projector(P, 1, _) -> {one, [], [{v, along(P), mu}]};
projector(P, 0, T) -> {{inverse, T}, [{vec, pt}], [{v, along(P), mu}]}.
along(p2) -> pt;
along(p3) -> q.
scalar(C, one) -> ast(C);
scalar(C, {inverse, T}) -> {mul, [ast(C), {pow, ast(T), -1}]}.

momentum(P) ->
    maps:get(P, #{pt => [{1, pt}], pb => [{1, pb}], k => [{1, k}], kt => [{1, k}, {1, pt}], kb => [{1, k}, {1, pb}], q => [{1, pt}, {-1, pb}],
                  % the incoming momenta of the three bosons minus the next one's, types b and c
                  lwb => [{1, pt}, {-2, k}, {1, pb}], wqb => [{1, k}, {-2, pb}, {1, pt}], qlb => [{1, pb}, {-2, pt}, {1, k}],
                  lwc => [{2, k}, {-1, pb}, {-1, pt}], wqc => [{2, pt}, {-1, k}, {-1, pb}], qlc => [{2, pb}, {-1, pt}, {-1, k}]}).

%%% Boxes

%% at the virtuality S and U = (pt - pu)^2, relative to the lowest order, twice the real part
-spec photon_boxes(num(), num(), par()) -> pair().
photon_boxes(S, U, #{qu := Qu, qd := Qd, la := La, mb := Mb, ml := Ml, t := T} = Par) ->
    {Qt, Qb} = first(Par),
    scale(2, sum([box(H, L, La, {Qh * Q, Qh * Q}, {S, U, T, Mb, Ml}) || {H, Qh} <- [{top, Qt}, {bottom, Qb}], {L, Q} <- [{up, Qu}, {down, Qd}], Q /= 0, Qh /= 0])).

-spec z_boxes(num(), num(), par()) -> pair().
z_boxes(S, U, #{qu := Qu, qd := Qd, t := T, model := #{sw := Sw, cw := C, z := Z}} = Par) ->
    {Qt, Qb} = first(Par),
    G = fun(Q, I) -> (I - Sw * Sw * Q) / (Sw * C) end,
    scale(2, sum([box(H, L, Z, {Gh * Gl, Gr * Gl}, {S, U, T, 0, 0}) || {H, Gh, Gr} <- [{top, G(Qt, 0.5), -Sw / C * Qt}, {bottom, G(Qb, -0.5), 0}], {L, Gl} <- [{up, G(Qu, 0.5)}, {down, G(Qd, -0.5)}]])).
first(Par) -> {maps:get(qt, Par, ?QT), maps:get(qb, Par, ?QB)}.

%% a boson of mass^2 V between the heavy line H and the light line L, next to the W; couplings of the left- and right-handed top quark
box(H, L, V, {Cl, Cr}, {S, U, T, B, Ml}) ->
    % (pt - pl)^2 for the light line pl that takes the boson
    Pl = case L of up -> U; down -> minus(minus(plus(T, plus(B, plus(Ml, Ml))), S), U) end,
    {Hp, Hm} = case H of top -> {[{1, k}, {-1, pt}], T}; bottom -> {[{1, k}, {1, pb}], B} end, Tl = half(minus(plus(T, Ml), Pl)),
    Fam = pq_ibp_family:new(#{loops => [k], ext => [pt, pb, pl], vars => [d],
                              props => [{1, [{1, k}], ast(V)}, {1, Hp, ast(Hm)}, {1, [{1, k}, {-1, pt}, {1, pb}], ast(1)}, {1, [{1, k}, {-1, pl}], ast(Ml)}],
                              kin => #{{pt, pt} => ast(T), {pb, pb} => ast(B), {pl, pl} => ast(Ml), {pt, pb} => ast(half(minus(plus(T, B), S))), {pt, pl} => ast(Tl),
                                       {pb, pl} => ast(minus(Tl, half(S)))}}),
    Other = [{1, pt}, {-1, pb}, {-1, pl}], {Pu, Pd} = case L of up -> {[{1, pl}], Other}; down -> {Other, [{1, pl}]} end,
    Mom = fun(P) -> maps:get(P, #{pt => [{1, pt}], pb => [{1, pb}], pu => Pu, pd => Pd, kt => [{1, pt}, {-1, k}], kb => [{1, pb}, {1, k}], kl => [{1, pl}, {-1, k}]}) end,
    {Sg, Ls} = case L of up -> {1, [{idx, ro}, {vec, kl}, {idx, nu}]}; down -> {-1, [{idx, nu}, {vec, kl}, {idx, ro}]} end,
    Trace = fun(Top, Light) -> [{vec, pb} | Top] ++ [{idx, si}, {vec, pu} | Light] ++ [{vec, pd}, {idx, si}] end,
    Terms = case H of
                top -> [{Cl, 1, [{idx, nu}, {vec, kt}, {idx, ro}, {vec, pt}]} | [{Cr, T, [{idx, nu}, {idx, ro}]} || Cr /= 0]];
                bottom -> [{Cl, 1, [{idx, ro}, {vec, kb}, {idx, nu}, {vec, pt}]}]
            end,
    % (pb + pl)^2 is the light line's invariant with the b quark
    P24 = case H of top -> Pl; bottom -> minus(minus(plus(plus(T, B), plus(Ml, Ml)), S), Pl) end,
    {P12, P23} = case H of top -> {T, B}; bottom -> {B, T} end, Inv = #{{1, 2} => P12, {2, 3} => P23, {3, 4} => Ml, {1, 4} => Ml, {1, 3} => S, {2, 4} => P24},
    {W, _} = series({add, [X || {_, X} <- expand(Fam, Mom, {0, 0, 0, 0}, ast(1), [], Trace([{idx, nu}, {vec, pt}], [{idx, nu}]))]}, 1),
    scale(Sg * (fl(S) - 1) / fl(W),
          sum([scale(C, evaluate(Fam, expand(Fam, Mom, {1, 1, 1, 1}, ast(X), [], Trace(Top, Ls)), {V, Hm, 1, Ml}, Inv, H)) || {C, X, Top} <- Terms])).

%% two neutral or two charged bosons of mass^2 M1 and M2 between two pairs of massless left-handed fermions, both of them in the channel of S > 0;
%% U < 0: the invariant of the box's other channel. The amplitude over that of one massless boson, 1 / S, without couplings: {pole, {real, imaginary part}}.
%% direct: the lowest order goes like (S + U)^2; crossed: like U^2.
-spec pair_box(direct | crossed, num(), num(), {num(), num()}) -> {float(), {float(), float()}}.
pair_box(Kind, S, U, {M1, M2}) ->
    Fam = pq_ibp_family:new(#{loops => [k], ext => [pt, pb, pl], vars => [d],
        props => [{1, [{1, k}], ast(M1)}, {1, [{1, k}, {-1, pt}], ast(0)}, {1, [{1, k}, {-1, pt}, {1, pb}], ast(M2)}, {1, [{1, k}, {-1, pl}], ast(0)}],
        kin => #{{pt, pt} => ast(0), {pb, pb} => ast(0), {pl, pl} => ast(0), {pt, pb} => ast(half(minus(0, S))), {pt, pl} => ast(half(minus(0, U))), {pb, pl} => ast(minus(0, half(plus(S, U))))}}),
    Rest = [{1, pt}, {-1, pb}, {-1, pl}], {Pu, Pd} = case Kind of direct -> {[{1, pl}], Rest}; crossed -> {Rest, [{1, pl}]} end,
    Mom = fun(P) -> maps:get(P, #{pt => [{1, pt}], pb => [{1, pb}], pu => Pu, pd => Pd, kt => [{1, pt}, {-1, k}], kl => [{1, pl}, {-1, k}]}) end,
    {Sg, Ls} = case Kind of direct -> {1, [{idx, ro}, {vec, kl}, {idx, nu}]}; crossed -> {-1, [{idx, nu}, {vec, kl}, {idx, ro}]} end,
    Trace = fun(Top, Light) -> [{vec, pb} | Top] ++ [{idx, si}, {vec, pu} | Light] ++ [{vec, pd}, {idx, si}] end,
    {W, _} = series({add, [X || {_, X} <- expand(Fam, Mom, {0, 0, 0, 0}, ast(1), [], Trace([{idx, nu}, {vec, pt}], [{idx, nu}]))]}, 1),
    Sum = expand(Fam, Mom, {1, 1, 1, 1}, ast(1), [], Trace([{idx, nu}, {vec, kt}, {idx, ro}, {vec, pt}], Ls)), C = Sg * fl(S) / fl(W),
    [{P, Re}, {_, Im}] = [evaluate(Fam, Sum, {M1, 0, M2, 0}, #{{1, 2} => 0, {2, 3} => 0, {3, 4} => 0, {1, 4} => 0, {1, 3} => S, {2, 4} => U}, {pair, Part}) || Part <- [1, 2]],
    {C * P, {C * Re, C * Im}}.

%%% From traces to numbers

%% [{Integral, Coefficient}] of a trace with factors {g, Mu, Nu}, {v, P, Mu}
expand(Fam, Mom, I, C0, Fs, Str0) ->
    {K0, Ds, Str} = contract(Fs, Str0, 0, []),
    [{I1, {mul, [C0, ast(C), {pow, {sym, d}, K + K0}, X]}} || {{K, Dots, []}, C} <- maps:to_list(pq_dirac:trace(Str)),
                                                              {I1, X} <- pq_ibp_family:numerator(Fam, I, [{Mom(A), Mom(B)} || {A, B} <- Ds ++ Dots])].

%% every index occurs twice in factors and string together: {power of d, scalar products, string}
contract([], Str, K, Ds) -> {K, Ds, Str};
contract([{g, A, A} | Fs], Str, K, Ds) -> contract(Fs, Str, K + 1, Ds);
contract([{g, A, B} | Fs], Str, K, Ds) -> contract([rename(F, B, A) || F <- Fs], [case X of {idx, B} -> {idx, A}; _ -> X end || X <- Str], K, Ds);
contract([{v, P, A} | Fs], Str, K, Ds) ->
    case lists:member({idx, A}, Str) of
        true -> contract(Fs, [case X of {idx, A} -> {vec, P}; _ -> X end || X <- Str], K, Ds);
        false ->
            [F] = [F || F <- Fs, element(3, F) =:= A orelse (element(1, F) =:= g andalso element(2, F) =:= A)], Rest = lists:delete(F, Fs),
            case F of {g, A, B} -> contract([{v, P, B} | Rest], Str, K, Ds); {g, B, A} -> contract([{v, P, B} | Rest], Str, K, Ds); {v, P2, A} -> contract(Rest, Str, K, [{P, P2} | Ds]) end
    end.
rename({g, X, Y}, B, A) -> R = fun(Z) when Z =:= B -> A; (Z) -> Z end, {g, R(X), R(Y)};
rename({v, P, X}, B, A) -> {v, P, if X =:= B -> A; true -> X end}.

-define(BITS, 200).
%% the sum of integrals with the lines' squared masses Ms and the invariants Inv between them
evaluate(Fam, Sum, Ms, Inv, Heavy) ->
    L = maps:to_list(maps:map(fun(_, X) -> {add, X} end, maps:groups_from_list(fun({I, _}) -> I end, fun({_, C}) -> C end, [X || {I, _} = X <- Sum, not pq_ibp_family:zero(Fam, I)]))),
    {ok, Red, _} = case L of [] -> {ok, [], #{}}; _ -> pq_ibp:reduce_sum(Fam, L, #{}) end, Mul = fun(A, B) -> pq_mp:mul(A, B, ?BITS) end, Add = fun(A, B) -> pq_mp:add(A, B, ?BITS) end,
    {P, F} = lists:foldl(fun({I, {N, D}}, {P0, F0}) ->
                                 {C0, C1} = series(N, D), {Mp, Mf} = master([J || J <- lists:seq(1, tuple_size(I)), element(J, I) =:= 1], Ms, Inv, Heavy), {A, B} = {mp(C0), mp(C1)},
                                 {Add(P0, Mul(A, Mp)), Add(F0, Add(Mul(A, Mf), Mul(B, Mp)))}
                         end, {mp(0), mp(0)}, Red),
    {pq_mp:to_float(P), pq_mp:to_float(F)}.

%% N / D at d = 4 - 2 e: {value, coefficient of e}, exact; polynomials of pq_sym_norm or expressions
series(N0, D0) ->
    [N, D] = [if is_map(X); is_list(X) -> poly(X); true -> {scalar, P} = pq_sym_norm:norm(X, #{}), poly(P) end || X <- [N0, D0]],
    At = fun(L) -> lists:foldl(fun({C, K}, A) -> plus(A, times(C, 1 bsl (2 * K))) end, 0, L) end,
    Slope = fun(L) -> lists:foldl(fun({C, K}, A) -> plus(A, times(C, K * (1 bsl (2 * max(0, K - 1))))) end, 0, L) end,
    {Dn, Dd} = q(At(D)), Dn =/= 0 orelse error({pq_cc_oneloop, pole_at_four}), Inv = if Dn < 0 -> {-Dd, -Dn}; true -> {Dd, Dn} end, V = times(At(N), Inv),
    {V, times(-2, times(Inv, minus(Slope(N), times(V, Slope(D)))))}.
poly(P) ->
    [case T of {{L, []}, {q, C, {0, 1}}} -> {C, power(L)}; {{q, C, {0, 1}}, {L, []}} -> {C, power(L)} end || T <- case is_map(P) of true -> maps:to_list(P); false -> P end].
power([]) -> 0;
power([{{sym, d}, {K, 1}}]) -> K.

%% {pole, finite part} of a scalar integral, kept in the process
master(L, Ms, Inv, Heavy) ->
    Key = {?MODULE, L, Ms, Inv, Heavy},
    case get(Key) of undefined -> V = master1(L, [element(J, Ms) || J <- L], Ms, Inv, Heavy), put(Key, V), V; V -> V end.
master1(L, _, {M1, _, M2, _}, Inv, {pair, Part}) ->
    {P, X} = pair_master(L, fl(M1), fl(M2), fl(maps:get({1, 3}, Inv)), fl(maps:get({2, 4}, Inv))), {if Part =:= 1 -> mp(P); true -> mp(0) end, mp(element(Part, X))};
master1([_], [M], _, _, _) -> {mp(M), re(pq_oneloop:a0(q(M), ?BITS))};
master1([I, J], [A, B], _, Inv, _) -> {mp(1), re(pq_oneloop:b0(q(maps:get({I, J}, Inv)), q(A), q(B), ?BITS))};
master1([I, J, K], [A, B, C], _, Inv, _) -> {mp(0), mp(triangle(maps:get({I, J}, Inv), maps:get({J, K}, Inv), maps:get({I, K}, Inv), A, B, C))};
master1(L, [V, H, W, M], Ms, Inv, Heavy) ->
    #{{1, 2} := P12, {2, 3} := P23, {3, 4} := P34, {1, 3} := S, {2, 4} := P} = Inv, {_, T} = lists:max([{fl(X), X} || X <- [P12, P23]]),
    case photon(V) of
        false ->
            % heavy_box/5 is for a decay only
            Box = case fl(S) > 0 andalso fl(S) < fl(T) andalso fl(P) > 0 andalso fl(P) < fl(T) of true -> fun pq_triangle:heavy_box/5; false -> fun pq_triangle:crossed_box/5 end,
            {mp(0), mp(Box(Heavy, fl(V), fl(T), fl(S), fl(P)))};
        % (1 - S) D0 = J - C0(photon, heavy, light)
        true ->
            {J, _} = pq_oneloop:soft_box(q(P), q(P23), q(P34), q(S), q(H), q(M), q(W), 100), {_, C} = master(lists:delete(3, L), Ms, Inv, Heavy),
            {mp(0), pq_mp:divide(pq_mp:sub(J, C, ?BITS), mp(minus(1, S)), ?BITS)}
    end.

%% the integrals of pair_box/4: {pole, {real, imaginary part}}, by dispersion in S what has the cut through both bosons
pair_master([I], M1, M2, _, _) -> M = element(I, {M1, 0.0, M2, 0.0}), if M == 0 -> {0, {0.0, 0.0}}; true -> {M, {M * (1 - math:log(M)), 0.0}} end;
pair_master([1, 3], M1, M2, S, _) -> D = pow2(S - M1 - M2) - 4 * M1 * M2, {1, {pq_ew:b0(S, M1, M2), case S > pow2(math:sqrt(M1) + math:sqrt(M2)) of true -> ?PI * math:sqrt(D) / S; false -> 0.0 end}};
pair_master([2, 4], _, _, _, U) -> {1, {pq_ew:b0(U, 0, 0), 0.0}};
pair_master([I, J], M1, M2, _, _) -> {1, {pq_ew:b0(0, element(I, {M1, 0, M2, 0}), element(J, {M1, 0, M2, 0})), 0.0}};
pair_master([1, _, 3], M1, M2, S, _) -> {A, B} = dispersion(fun(X, A, B) -> math:log((A + B) * (A + B) * X * X / 4 / M1 / M2) / X end, M1, M2, S), {0, {-A, -B}};
pair_master([2, 3, 4], _, M2, _, U) -> {0, {massless_corner(U, M2), 0.0}};
pair_master([1, 2, 4], M1, _, _, U) -> {0, {massless_corner(U, M1), 0.0}};
pair_master([1, 2, 3, 4], M1, M2, S, U) ->
    {0, dispersion(fun(X, _, B) -> Y = -4 * B * B * U / X, R = math:sqrt(1 + 16 * M1 * M2 / X / X / Y), 4 * B / X / X * 2 / Y / R * math:log((R + 1) * (R + 1) * Y * X * X / 16 / M1 / M2) end, M1, M2, S)}.
%% C0(0, 0, U; 0, 0, M), U < 0
massless_corner(U, M) -> (pq_eps:li2(1 + U / M) - ?PI * ?PI / 6) / -U.
pow2(X) -> X * X.
%% the integral of F over X from (m1 + m2)^2 with 1 / (X - S - i 0)
dispersion(F, M1, M2, S) ->
    X0 = pow2(math:sqrt(M1) + math:sqrt(M2)), D = pow2(math:sqrt(M1) - math:sqrt(M2)), H = fun(X) -> B = math:sqrt((X - X0) * (X - D)) / X, F(X, 1 - (M1 + M2) / X, B) end,
    % X = From + Sg exp y
    Q = fun(K, From, Sg, A, B) ->
                N = max(4, round(2 * (B - A))), St = (B - A) / N,
                lists:sum([begin E = math:exp(A + St * (J + (Z + 1) / 2)), St / 2 * W * E * K(From + Sg * E) end || J <- lists:seq(0, N - 1), {Z, W} <- pq_top_gluon:legendre(16)])
        end,
    Lo = math:log(X0) - 30, Hi = math:log(max(X0, abs(S))) + 40, All = fun(X) -> H(X) / (X - S) end,
    if S > X0 ->
           % the value at S is taken out from the threshold to twice the distance; nodes gather at the threshold and at S
           W = S - X0, Hs = H(S), P = fun(X) -> (H(X) - Hs) / (X - S) end, Mid = math:log(W / 2),
           {Q(P, X0, 1, min(Lo, Mid - 25), Mid) + Q(P, S, -1, Mid - 25, Mid) + Q(P, S, 1, Mid - 25, math:log(W)) + Q(All, X0, 1, math:log(2 * W), Hi), ?PI * Hs};
       true -> {Q(All, X0, 1, Lo, Hi), 0.0}
    end.

photon(M) -> X = fl(M), X > 0 andalso X < 1.0e-9.

%% the photon's mass is needed only between two lines on their shells
triangle(P1, P2, P3, A, B, C) ->
    [X1, X2, X3, Ma, Mb, Mc] = [fl(X) || X <- [P1, P2, P3, A, B, C]],
    case [photon(X) || X <- [A, B, C]] of
        [true, _, _] -> soft_or_not({X1, Mb}, {X3, Mc}, X2, Ma);
        [_, true, _] -> soft_or_not({X1, Ma}, {X2, Mc}, X3, Mb);
        [_, _, true] -> soft_or_not({X3, Ma}, {X2, Mb}, X1, Mc);
        _ -> pq_triangle:c0(X1, X2, X3, Ma, Mb, Mc)
    end.
soft_or_not({P, P}, {Q, Q}, S, La) -> pq_triangle:soft(S, P, Q, La);
soft_or_not({M, M}, {P, W}, S, _) -> pq_triangle:photon(M, W, S, P);
soft_or_not({P, W}, {M, M}, S, _) -> pq_triangle:photon(M, W, S, P).

%%% Fields

%% the constant of the left-handed field of a fermion of mass^2 M, charge Q, isospin I; its partner has the mass^2 P
-spec field(num(), number(), float(), num(), {num(), pq_ew:model()}) -> pair().
field(M, Q, I, P, {La, #{sw := Sw, cw := C, z := Z, h := H}}) ->
    G = (I - Sw * Sw * Q) / (Sw * C), R = -Sw / C * Q, Y = fl(M) / (4 * Sw * Sw), Yp = fl(P) / (2 * Sw * Sw), One = {0.0, 1.0}, V = fun(X, F, Ct) -> scale(X, add(scale(2, F), scale(Ct, One))) end,
    Left = fun(B, Ct) -> sum([V(Q * Q, B(M, La), Ct), V(G * G, B(M, Z), Ct), scale(Y, add(B(M, Z), B(M, H))), V(1 / (2 * Sw * Sw), B(P, 1), Ct), scale(Yp, B(P, 1))]) end,
    Right = fun(B, Ct) -> sum([V(Q * Q, B(M, La), Ct), V(R * R, B(M, Z), Ct), scale(Y, add(B(M, Z), B(M, H))), scale(2 * Y, B(P, 1))]) end,
    D1 = fun(A, B) -> db1(M, A, B) end, D0 = fun(A, B) -> db0(M, A, B) end,
    Ds = sum([scale(4 * Q * Q, D0(M, La)), scale(4 * G * R, D0(M, Z)), scale(Y, sub(D0(M, Z), D0(M, H)))]),
    add(Left(fun(A, B) -> b1(M, A, B) end, 1), scale(fl(M), sum([Left(D1, 0), Right(D1, 0), scale(2, Ds)]))).

%% - d Sigma_W / d k^2 on the shell, with the photon's mass in the infrared divergent term
-spec w_field(num(), pq_ew:model()) -> pair().
w_field(La, Mo) ->
    E = 1.0e-4, B = fun(X) -> {1.0, pq_ew:b0(X, 1.0, 0.0)} end, A = {1.0, pq_ew:b0(0, 1.0, 1.0)},
    Massless = fun(K) -> scale(2 / 3, sum([scale(2 + 5 * K, B(K)), scale(-2, A), scale(-1 / K, sub(B(K), B(0))), {0.0, K / 3}])) end,
    W = fun(K) -> add(pq_ew:self_energy(ww, K, Mo), Massless(K)) end, B1 = b0(1, 1, La), D = db0(1, 1, La),
    sub(scale(2 / 3, sum([scale(5, B1), scale(6, D), sub(B1, b0(0, 1, La)), {0.0, 1 / 3}])), scale(1 / (2 * E), sub(W(1 + E), W(1 - E)))).

b0(K, A, B) -> {1.0, fl(re(pq_oneloop:b0(q(K), q(A), q(B), 120)))}.
db0(K, A, B) -> {0.0, fl(re(pq_oneloop:db0(q(K), q(A), q(B), 160)))}.
b1(K, A, B) -> sub(scale((fl(B) - fl(A)) / (2 * fl(K)), sub(b0(K, A, B), b0(0, A, B))), scale(0.5, b0(K, A, B))).
db1(K, A, B) -> X = (fl(B) - fl(A)) / (2 * fl(K)), add(scale(-X / fl(K), sub(b0(K, A, B), b0(0, A, B))), scale(X - 0.5, db0(K, A, B))).

%%% Numbers

%% exact rationals, also of floats
q(X) when is_integer(X) -> {X, 1};
q({N, D}) -> {N, D};
q(X) when is_float(X) -> dyadic(X, 0).
dyadic(X, K) when X == trunc(X) -> reduce(trunc(X), 1 bsl K);
dyadic(X, K) -> dyadic(X * 2, K + 1).
reduce(N, D) -> G = max(1, gcd(abs(N), D)), {N div G, D div G}.
gcd(A, 0) -> A;
gcd(A, B) -> gcd(B, A rem B).
plus(X, Y) -> {A, B} = q(X), {C, D} = q(Y), reduce(A * D + B * C, B * D).
minus(X, Y) -> plus(X, times(-1, Y)).
times(X, Y) -> {A, B} = q(X), {C, D} = q(Y), reduce(A * C, B * D).
half(X) -> times(X, {1, 2}).
ast(X) -> {N, D} = q(X), {rat, N, D}.
mp(X) -> {N, D} = q(X), pq_mp:divide(pq_mp:from(N, ?BITS), pq_mp:from(D, ?BITS), ?BITS).
fl({mp, _, _} = X) -> pq_mp:to_float(X);
fl({N, D}) -> N / D;
fl(X) -> float(X).
re({X, _}) -> X.
scale(K, {A, B}) -> {K * A, K * B}.
add({A, B}, {C, D}) -> {A + C, B + D}.
sub({A, B}, {C, D}) -> {A - C, B - D}.
sum(L) -> lists:foldl(fun add/2, {0.0, 0.0}, L).
