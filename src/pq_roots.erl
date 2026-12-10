%% Root finding and one-dimensional minimisation (request from satellite-swarm-eagents, math inventory areas 8, 11, 12;
%% phase M2): the least argument reaching a target (doubling then bisection, as swarm_avoid:search/3), bisection,
%% Brent's method, golden-section minimisation (as swarm_formation and swarm_conjunction), and linear interpolation.
-module(pq_roots).
-export([search/4, bisect/5, brent/4, golden_min/4, interpolate/3]).

-define(PHI, 0.6180339887498949).

%% the least X in (0, Max] with F(X) >= Target, F nondecreasing: doubling from X0, then K bisections ({ok, X} with
%% F(X) >= Target, X within (Max-bracket)/2^K of the least one; error when F(Max) < Target)
search(F, Target, Max, #{x0 := X0} = Opts) ->
    K = maps:get(bisections, Opts, 30),
    case grow(F, Target, X0, Max) of
        {ok, Lo, Hi} -> {ok, bisect(F, Target, Lo, Hi, K)};
        error -> error
    end.

grow(F, Target, X, Max) ->
    D = min(X, Max),
    case F(D) >= Target of
        true -> {ok, D / 2, D};
        false when D >= Max -> error;
        false -> grow(F, Target, X * 2, Max)
    end.

%% K bisections of [Lo, Hi], keeping F(Hi) >= Target (the invariant): returns Hi
bisect(_, _, _, Hi, 0) -> Hi;
bisect(F, Target, Lo, Hi, K) ->
    Mid = (Lo + Hi) / 2,
    case F(Mid) >= Target of
        true -> bisect(F, Target, Lo, Mid, K - 1);
        false -> bisect(F, Target, Mid, Hi, K - 1)
    end.

%% a root of F in [A, B] (F(A), F(B) of opposite signs) by Brent's method: {ok, X} | {error, not_bracketed}
%% (R. P. Brent, Algorithms for Minimization without Derivatives, 1973, chapter 4). Opts: tol (default 1e-12), max_iter.
brent(F, A0, B0, Opts) ->
    Tol = maps:get(tol, Opts, 1.0e-12), Max = maps:get(max_iter, Opts, 200),
    Fa0 = F(A0), Fb0 = F(B0),
    case Fa0 * Fb0 > 0 of
        true -> {error, not_bracketed};
        false ->
            {A, B, Fa, Fb} = case abs(Fa0) < abs(Fb0) of true -> {B0, A0, Fb0, Fa0}; false -> {A0, B0, Fa0, Fb0} end,
            brent_loop(F, A, B, A, Fa, Fb, Fa, true, 0.0, Tol, Max)
    end.

brent_loop(_, _, B, _, _, Fb, _, _, _, _, 0) -> _ = Fb, {ok, B};
brent_loop(F, A, B, C, Fa, Fb, Fc, Mflag, D, Tol, K) ->
    case Fb == 0 orelse abs(B - A) < Tol of
        true -> {ok, B};
        false ->
            S0 = case Fa =/= Fc andalso Fb =/= Fc of
                     true -> A * Fb * Fc / ((Fa - Fb) * (Fa - Fc)) + B * Fa * Fc / ((Fb - Fa) * (Fb - Fc)) + C * Fa * Fb / ((Fc - Fa) * (Fc - Fb));
                     false -> B - Fb * (B - A) / (Fb - Fa)
                 end,
            Lo = (3 * A + B) / 4,
            Bad = not ((S0 > min(Lo, B)) andalso (S0 < max(Lo, B)))
                  orelse (Mflag andalso abs(S0 - B) >= abs(B - C) / 2)
                  orelse ((not Mflag) andalso abs(S0 - B) >= abs(C - D) / 2)
                  orelse (Mflag andalso abs(B - C) < Tol)
                  orelse ((not Mflag) andalso abs(C - D) < Tol),
            {S, Mf} = case Bad of true -> {(A + B) / 2, true}; false -> {S0, false} end,
            Fs = F(S),
            {A1, Fa1, B1, Fb1} = case Fa * Fs < 0 of true -> {A, Fa, S, Fs}; false -> {S, Fs, B, Fb} end,
            {A2, B2, Fa2, Fb2} = case abs(Fa1) < abs(Fb1) of true -> {B1, A1, Fb1, Fa1}; false -> {A1, B1, Fa1, Fb1} end,
            brent_loop(F, A2, B2, B, Fa2, Fb2, Fb, Mf, C, Tol, K - 1)
    end.

%% the minimum of a unimodal F on [A, B] by golden-section search: {X, F(X)} after Iter reductions (Opts iter, default
%% 40: the bracket shrinks by 0.618^Iter), the midpoint of the last bracket (as swarm_conjunction:golden/4)
golden_min(F, A, B, Opts) -> golden(F, A, B, maps:get(iter, Opts, 40)).
golden(F, Lo, Hi, 0) -> T = (Lo + Hi) / 2, {T, F(T)};
golden(F, Lo, Hi, K) ->
    X1 = Hi - ?PHI * (Hi - Lo), X2 = Lo + ?PHI * (Hi - Lo),
    case F(X1) < F(X2) of
        true -> golden(F, Lo, X2, K - 1);
        false -> golden(F, X1, Hi, K - 1)
    end.

%% linear interpolation between A and B at S (clamped to [0, 1])
interpolate(A, B, S0) -> S = max(0.0, min(1.0, S0)), A + (B - A) * S.
