%% Multiple zeta values and multiple polylogarithms at arbitrary precision (plan "brane theory and M-theory", BR4):
%% the numbers of string amplitudes' alpha' expansions and of perturbative quantum field theory.
%%
%%   zeta(s1, .., sk) = sum_(n1 > .. > nk >= 1) n1^-s1 .. nk^-sk   (s1 >= 2)
%%   Li_(s1, .., sk)(x) = sum_(n1 > .. > nk >= 1) x^n1 n1^-s1 .. nk^-sk
%%
%% Method (J. M. Borwein, D. M. Bradley, D. J. Broadhurst, P. Lisoněk, Special values of multiple polylogarithms,
%% Trans. Amer. Math. Soc. 353 (2001) 907, arXiv:math/9910045, https://arxiv.org/abs/math/9910045, section 7): zeta(s)
%% is the iterated integral over 1 > t1 > .. > tn > 0 of its word in w0 = dt/t, w1 = dt/(1 - t),
%% x0^(s1 - 1) x1 .. x0^(sk - 1) x1. Splitting the simplex at t = 1/2 and substituting t = 1 - u in the upper part
%% (which swaps w0 and w1 and reverses the order) gives the Hölder convolution with p = 2:
%%   zeta(w) = sum_(j = 0..n) Li(reverse(dual(w_1 .. w_j)))(1/2) Li(w_(j+1) .. w_n)(1/2),
%% each piece a multiple polylogarithm at 1/2, whose nested sums converge like 2^-n: about P + 20 terms for P bits.
%% Exact rational arithmetic is not needed: pq_mp numbers with guard bits.
-module(pq_mzv).
-export([zeta/2, li_half/2, evaluate/2]).

%% zeta(s1, .., sk) to D decimal digits: {ok, Digits}
evaluate(S, D) ->
    P = ceil(D * 3.3219280948873622) + 16,
    {ok, pq_mp:to_string(zeta(S, P), D)}.

%% zeta(s1, .., sk) at P bits (an mp number)
zeta([S1 | _] = S, P) when S1 >= 2 ->
    W = P + 32 + 4 * length(S),
    Word = word(S),
    N = length(Word),
    Sum = lists:foldl(fun(J, Acc) ->
                              {Pre, Post} = lists:split(J, Word),
                              A = li_word(lists:reverse([1 - L || L <- Pre]), W),
                              B = li_word(Post, W),
                              pq_mp:add(Acc, pq_mp:mul(A, B, W), W)
                      end, pq_mp:from(0, W), lists:seq(0, N)),
    pq_mp:from(Sum, P).

%% the word x0^(s1-1) x1 .. x0^(sk-1) x1 as a list of 0 and 1
word(S) -> lists:append([lists:duplicate(A - 1, 0) ++ [1] || A <- S]).

%% the multiple polylogarithm of a word ending in 1 (or empty) at 1/2
li_word([], W) -> pq_mp:from(1, W);
li_word(Word, W) ->
    1 = lists:last(Word),
    li_half(indices(Word), W).

indices(Word) -> indices(Word, 1, []).
indices([], _, Acc) -> lists:reverse(Acc);
indices([0 | Rest], A, Acc) -> indices(Rest, A + 1, Acc);
indices([1 | Rest], A, Acc) -> indices(Rest, 1, [A | Acc]).

%% Li_(a1, .., am)(1/2) at W bits: with C_j(n) = sum_(n > n_(j+1) > .. > n_m >= 1) prod_(i>j) n_i^-a_i (C_m = 1),
%% C_j(n + 1) = C_j(n) + n^-a_(j+1) C_(j+1)(n), and the sum is sum_n 2^-n n^-a1 C_1(n)
li_half(As, W) ->
    M = length(As),
    Nmax = W + 8 * M + 16,
    Zero = pq_mp:from(0, W),
    C0 = maps:from_list([{J, Zero} || J <- lists:seq(1, M - 1)] ++ [{M, pq_mp:from(1, W)}]),
    {Sum, _} = lists:foldl(
                 fun(Nn, {S, C}) ->
                         Inv = fun(A) -> pq_mp:divide(pq_mp:from(1, W), pq_mp:from(ipow(Nn, A), W), W) end,
                         Term = pq_mp:mul(pq_mp:ldexp(Inv(hd(As)), -Nn), maps:get(1, C), W),
                         % advance C_j(n) -> C_j(n + 1), from the outside in (C_j needs C_(j+1)(n), not yet updated)
                         C2 = lists:foldl(fun(J, Acc) ->
                                                  Acc#{J => pq_mp:add(maps:get(J, C), pq_mp:mul(Inv(lists:nth(J + 1, As)), maps:get(J + 1, C), W), W)}
                                          end, C, lists:seq(1, M - 1)),
                         {pq_mp:add(S, Term, W), C2}
                 end, {Zero, C0}, lists:seq(1, Nmax)),
    Sum.

ipow(_, 0) -> 1;
ipow(X, K) -> X * ipow(X, K - 1).
