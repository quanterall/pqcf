%% Clifford algebras in any dimension and signature (plan "brane theory and M-theory", BR2), symbolically: no
%% matrices. An element is a sum of antisymmetrised products Γ^(a1..ak) of the frame gamma matrices, coefficients in
%% pq_radfun (functions of the coordinates, exactly).
%%
%% {Γ^a, Γ^b} = 2 η^ab, η = diag(Signature), each entry 1 or -1 (frame indices 1..D; for a Lorentzian metric the
%% first is the time direction, -1). For distinct indices Γ^(a1..ak) = Γ^a1 .. Γ^ak, so the antisymmetrised products
%% are the blades of an orthonormal basis and their product is exact:
%%   Γ^A Γ^B = (-1)^#{(a, b) in A x B : a > b} prod_(c in A ∩ B) η^cc  Γ^(A Δ B).
%%
%% An element is #{Blade => C}, Blade a sorted list of frame indices, C a pq_radfun element over NV variables. In odd
%% dimensions an irreducible representation identifies the top blade Γ^(1..D) with a multiple of the identity:
%% Γ^(1..D) = 1 when its square is 1 (eleven-dimensional Lorentzian signature), chosen once here; such an algebra is
%% made with Opts #{odd => identify}. The trace on the 2^floor(D/2)-dimensional spinors is then 2^floor(D/2) times the
%% scalar part, and the rank of a projector is its trace.
-module(pq_clifford).
-export([new/2, new/3, gamma/2, one/1, scalar/2, add/2, sub/2, neg/1, scale/2, mul/3, mul_list/2, is_zero/1, equal/2,
         scalar_part/1, trace/2, projector/2, spinor_dim/1, part/2]).

%% an algebra: {clifford, Signature, NV, Identify}
new(Signature, NV) -> new(Signature, NV, #{}).
new(Signature, NV, Opts) ->
    D = length(Signature),
    Identify = case D rem 2 =:= 1 andalso maps:get(odd, Opts, keep) =:= identify of
                   true ->
                       % (Γ^(1..D))^2 = (-1)^(D(D-1)/2) prod η: identified with 1 only when that is 1
                       Sq = sgn_pow(D * (D - 1) div 2) * lists:foldl(fun(E, P) -> P * E end, 1, Signature),
                       % otherwise the top blade is a multiple of i and stays in the algebra
                       Sq =:= 1;
                   false -> false
               end,
    {clifford, Signature, NV, Identify}.

spinor_dim({clifford, Sig, _, _}) -> 1 bsl (length(Sig) div 2).

one({clifford, _, NV, _}) -> #{[] => pq_radfun:one(NV)}.

%% a pq_radfun element times the identity
scalar(_, C) ->
    case pq_radfun:is_zero(C) of true -> #{}; false -> #{[] => C} end.

%% Γ^(a1 .. ak) for a list of frame indices in any order (repeated ones contracted with η): the product
gamma(Alg, []) -> one(Alg);
gamma(Alg, Ixs) -> mul_list(Alg, [#{[I] => pq_radfun:one(nv(Alg))} || I <- Ixs]).

nv({clifford, _, NV, _}) -> NV.

add(A, B) ->
    maps:fold(fun(K, C, Acc) ->
                      S = pq_radfun:add(maps:get(K, Acc, #{}), C),
                      case pq_radfun:is_zero(S) of true -> maps:remove(K, Acc); false -> Acc#{K => S} end
              end, A, B).

neg(A) -> maps:map(fun(_, C) -> pq_radfun:neg(C) end, A).
sub(A, B) -> add(A, neg(B)).

%% a pq_radfun element times a Clifford element
scale(C, A) ->
    case pq_radfun:is_zero(C) of
        true -> #{};
        false -> maps:filter(fun(_, X) -> not pq_radfun:is_zero(X) end, maps:map(fun(_, X) -> pq_radfun:mul(C, X) end, A))
    end.

mul(Alg, A, B) ->
    lists:foldl(fun({Ka, Ca}, Acc) ->
                        lists:foldl(fun({Kb, Cb}, Acc2) ->
                                            {S, K} = blade_mul(Alg, Ka, Kb),
                                            C = pq_radfun:mul(Ca, Cb),
                                            add(Acc2, #{K => case S of 1 -> C; -1 -> pq_radfun:neg(C) end})
                                    end, Acc, maps:to_list(B))
                end, #{}, maps:to_list(A)).

mul_list(Alg, [X | Xs]) -> lists:foldl(fun(Y, Acc) -> mul(Alg, Acc, Y) end, X, Xs).

%% Γ^A Γ^B = sign Γ^(A Δ B); in an identified odd algebra the top blade becomes the identity
blade_mul({clifford, Sig, _, Identify}, A, B) ->
    Swaps = length([1 || X <- A, Y <- B, X > Y]),
    Eta = lists:foldl(fun(C, P) -> P * lists:nth(C, Sig) end, 1, [C || C <- A, lists:member(C, B)]),
    K = lists:sort((A -- B) ++ (B -- A)),
    S = sgn_pow(Swaps) * Eta,
    D = length(Sig),
    case Identify andalso length(K) > D div 2 of
        true ->
            % Γ^K = Γ^K Γ^(1..D) Γ^(1..D)^-1 ... with Γ^(1..D) = 1: Γ^K = Γ^K Γ^(1..D), a blade of grade D - |K|
            {S2, K2} = blade_mul({clifford, Sig, 0, false}, K, lists:seq(1, D)),
            {S * S2, K2};
        false -> {S, K}
    end.

is_zero(A) -> map_size(A) =:= 0.
equal(A, B) -> is_zero(sub(A, B)).

%% the coefficient of the identity
scalar_part(A) -> maps:get([], A, #{}).

%% the trace on the spinors: 2^floor(D/2) times the scalar part (Γ^A is traceless for A nonempty, and in an
%% identified odd algebra the top blade has been replaced by 1)
trace(Alg, A) -> pq_radfun:mul(pq_radfun:const(spinor_dim(Alg), nv(Alg)), scalar_part(A)).

%% (1 + S Γ^Ixs) / 2 for a product of distinct indices whose square is 1; S = 1 or -1
projector(Alg, {S, Ixs}) ->
    G = gamma(Alg, Ixs),
    Sq = mul(Alg, G, G),
    equal(Sq, one(Alg)) orelse throw({clifford, {not_an_involution, Ixs}}),
    Half = pq_radfun:const({1, 2}, nv(Alg)),
    scale(Half, add(one(Alg), scale(pq_radfun:const(S, nv(Alg)), G))).

%% the grade-K part
part(A, K) -> maps:filter(fun(B, _) -> length(B) =:= K end, A).

sgn_pow(N) -> case N rem 2 of 0 -> 1; 1 -> -1 end.
