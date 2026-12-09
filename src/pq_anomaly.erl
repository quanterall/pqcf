%% Anomaly polynomials from characteristic classes (plan "brane theory and M-theory", BR3), exactly.
%%
%% Ten-dimensional N = 1 supergravity with super-Yang-Mills of gauge group G (dimension n): the gravitino, the dilatino
%% (opposite chirality) and the gaugino give, in the Chern roots y_1 .. y_5 of the curvature and the weights mu of
%% G's adjoint representation (L. Alvarez-Gaumé, E. Witten, Nucl. Phys. B 234 (1984) 269; M. B. Green, J. H. Schwarz,
%% Phys. Lett. B 149 (1984) 117),
%%   I_12 = [ Â(R) ( sum_i 2 cosh y_i - 2 + sum_mu e^(mu . x) ) ]_(12-form),  Â(R) = prod_i (y_i/2) / sinh(y_i/2),
%% up to normalisation. Written in the power sums r_k = sum_i y_i^(2k) (form degree 4k) and T_k = sum_mu (mu . x)^(2k)
%% = Tr_adj F^(2k), using log((z/2)/sinh(z/2)) = - sum_k B_(2k) z^(2k) / (2k (2k)!):
%%   Â = exp(- r1/24 + r2/2880 - r3/181440 + ..),  sum_mu e^(mu . x) = n + sum_k T_k / (2k)!.
%% The result is a polynomial in the variables [n, r1, r2, r3, t1, t2, t3] (pq_sym_gcd's form); the anomaly cancels by
%% the Green-Schwarz mechanism when, for the group's trace relations, it factorises as Y_4 X_8.
-module(pq_anomaly).
-export([ten_d/0, vars/0, substitute/3, factor/2, to_ast/2, weight/1]).

-define(VARS, [n, r1, r2, r3, t1, t2, t3]).
-define(W, [0, 1, 2, 3, 1, 2, 3]).    % weight = form degree / 4

vars() -> ?VARS.

%% I_12: the weight-3 (twelve-form) part of Â (n + 8 + sum_k (2 r_k + T_k)/(2k)!)
ten_d() ->
    % Â = exp(E), E = -r1/24 + r2/2880 - r3/181440, truncated at weight 3
    E = poly([{[0, 1, 0, 0, 0, 0, 0], {-1, 24}}, {[0, 0, 1, 0, 0, 0, 0], {1, 2880}}, {[0, 0, 0, 1, 0, 0, 0], {-1, 181440}}]),
    Ahat = exp_trunc(E, 3),
    % the tangent-bundle Chern character minus 2 plus the gauge one: n + 8 + sum_k (2 r_k + t_k) / (2k)!
    Ch = poly([{[1, 0, 0, 0, 0, 0, 0], 1}, {zero(), 8}] ++
              [{unit(1 + K), {2, fact(2 * K)}} || K <- [1, 2, 3]] ++
              [{unit(4 + K), {1, fact(2 * K)}} || K <- [1, 2, 3]]),
    part(mul(Ahat, Ch, 3), 3).

%% replace variables by polynomials: Subs = #{Var => {Poly, NewVars}} all over the same NewVars; the result is over
%% NewVars (variables of I_12 not replaced must be among NewVars)
substitute(P, Subs, NewVars) ->
    NN = length(NewVars),
    Img = fun(V) -> case maps:find(V, Subs) of
                        {ok, Q} -> Q;
                        error ->
                            case lists:member(V, NewVars) of
                                true -> #{[case W of V -> 1; _ -> 0 end || W <- NewVars] => 1};
                                false -> throw({anomaly, {unsubstituted, V}})
                            end
                    end end,
    Images = [Img(V) || V <- ?VARS],
    maps:fold(fun(Exps, C, Acc) ->
                      T = lists:foldl(fun({Q, K}, M) -> pmul(M, ppow(Q, K, NN)) end, #{lists:duplicate(NN, 0) => C},
                                      lists:zip(Images, Exps)),
                      padd(Acc, T)
              end, #{}, P).

%% factor over the rationals: {Constant, [{Factor expression, Multiplicity}]}
factor(P, Vars) ->
    {C, Fs} = pq_sym_factor:factor(P),
    {C, [{to_ast(F, Vars), M} || {F, M} <- Fs]}.

to_ast(P, Vars) ->
    {ok, E} = pq_symbolic:canonicalise(pq_sym_gcd:to_ast(P, Vars)),
    E.

%% the weight (form degree / 4) of each monomial present
weight(P) -> lists:usort([lists:sum([E * W || {E, W} <- lists:zip(Es, ?W)]) || Es <- maps:keys(P)]).

%%% Polynomials over ?VARS, truncated by weight

zero() -> lists:duplicate(length(?VARS), 0).
unit(I) -> [case J of I -> 1; _ -> 0 end || J <- lists:seq(1, length(?VARS))].
poly(Terms) -> lists:foldl(fun({E, C}, Acc) -> padd(Acc, #{E => cn(C)}) end, #{}, Terms).

wt(Es) -> lists:sum([E * W || {E, W} <- lists:zip(Es, ?W)]).
part(P, W) -> maps:filter(fun(Es, _) -> wt(Es) =:= W end, P).
trunc(P, W) -> maps:filter(fun(Es, _) -> wt(Es) =< W end, P).
mul(A, B, W) -> trunc(pmul(A, B), W).

exp_trunc(E, W) ->
    {S, _} = lists:foldl(fun(M, {Acc, Pow}) ->
                                 P2 = mul(Pow, E, W),
                                 {padd(Acc, scale(P2, {1, fact(M)})), P2}
                         end, {#{zero() => 1}, #{zero() => 1}}, lists:seq(1, W)),
    S.

pmul(A, B) -> pq_sym_gcd:mul(A, B).
ppow(_, 0, N) -> #{lists:duplicate(N, 0) => 1};
ppow(P, K, N) -> pmul(P, ppow(P, K - 1, N)).
scale(P, Q) -> maps:map(fun(_, C) -> cn(qmul(qq(C), Q)) end, P).
padd(A, B) -> maps:filter(fun(_, C) -> C =/= 0 end,
                          maps:fold(fun(K, V, Acc) -> Acc#{K => cn(qadd(qq(maps:get(K, Acc, 0)), qq(V)))} end, A, B)).

fact(0) -> 1;
fact(N) -> N * fact(N - 1).
qq(A) when is_integer(A) -> {A, 1};
qq(Q) -> Q.
qn({A, B}) when B < 0 -> qn({-A, -B});
qn({A, B}) -> G = max(1, gcd(abs(A), B)), {A div G, B div G}.
qadd({A, B}, {C, D}) -> qn({A * D + C * B, B * D}).
qmul({A, B}, {C, D}) -> qn({A * C, B * D}).
cn(A) when is_integer(A) -> A;
cn(Q) -> case qn(Q) of {X, 1} -> X; R -> R end.
gcd(A, 0) -> A;
gcd(A, B) -> gcd(B, A rem B).
