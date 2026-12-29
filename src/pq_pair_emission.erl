%% An additional pair of leptons in Z -> l- l+ from a virtual photon, and what it does to the mass spectrum of l- l+, for the comparison with
%% https://arxiv.org/abs/1706.05571.
%%
%% kernel/3 is the probability per mass^2 Q of l- l+ from the factorized form of soft pairs with the exact phase space (final), as derived there, or for a pair from the
%% initial state (initial). decay/1 has the exact lowest order Z -> l- l+ f- f+ with all masses; its event loop is in Rust (native/pq_nif/src/pairs.rs).
%% Virtual pairs restore the total rate: a spectrum f(s) of the pair changes by delta(Q) = int ds f(s) k(s, Q) / f(Q) - P(Q), P the probability at the mass^2 Q.
%% leading/3 is the same in leading logarithms: l^2 (2/3 P + R), l = alpha / (2 pi) (log(s / m^2) - 1), P = [(1 + x^2) / (1 - x)]_+ and
%% R = (1 - x)(4 + 7 x + 4 x^2) / (3 x) + 2 (1 + x) log x.
-module(pq_pair_emission).
-export([kernel/3, probability/2, correction/3, leading/3, spectrum/1, decay/1]).

-define(PI, 3.141592653589793).
-define(LOW, -16.0).

%% kind: final or initial; ml, mf: masses of the emitting and the emitted leptons; energy: greatest energy of the pair f- f+ where Z is at rest; top: end of the
%% spectrum; singlet: whether leading/3 has R; mlog: mass in its logarithm, mf if absent
parameters(O) -> maps:merge(#{kind => final, ml => 0.1056583745, mf => 0.51099895e-3, alpha => 1 / 137.035999084, energy => 1.0e9, top => 200.0, mz => 91.1876, gz => 2.4952, sw2 => 0.2312, singlet => true}, O).

%% per GeV^2, for the squared masses S before and Q after the emission
-spec kernel(float(), float(), map()) -> float().
kernel(S, Q, O) ->
    #{kind := Kind, ml := Ml, mf := Mf, alpha := Al, energy := E} = parameters(O), {W, M2} = {math:sqrt(S), Ml * Ml}, D = W - math:sqrt(Q), Up = min(D * D, 2 * W * E - S + Q), Lo = 4 * Mf * Mf,
    case Up > Lo * (1 + 1.0e-12) of
        false -> 0.0;
        true ->
            -2 / 3 / S * Al * Al / ?PI / ?PI * integral(fun(Y) -> K = math:exp(Y), R = max(0.0, 1 - Lo / K), L2 = max(0.0, (S - Q - K) * (S - Q - K) - 4 * Q * K), L = math:sqrt(L2),
                {X, A} = case Kind of final -> {Q, S - Q - K}; initial -> {S, S - Q + K} end, B = math:sqrt(1 - 4 * M2 / X), C = K * X + M2 / X * L2, F = case Kind of final -> B; initial -> 1.0 end,
                math:sqrt(R) * (1 + Lo / 2 / K) * (M2 * F * L / C + (X - 2 * M2) / A * case Kind of final -> 1.0; initial -> 1 / B end * math:log(4 * C / (A + B * L) / (A + B * L))) end, math:log(Lo), math:log(Up), 2.5)
    end.

%% of an additional pair in the decay at the mass M, in parts of the lowest order
-spec probability(float(), map()) -> float().
probability(M, O) ->
    #{ml := Ml, mf := Mf, energy := E} = parameters(O), F = fun(U) -> D = math:exp(U), W = M - 2 * Mf - D, 2 * W * D * kernel(M * M, W * W, O) end, T = M - 2 * Ml - 2 * Mf,
    % a limit E of the pair's energy changes the greatest mass of the pair from M - W = E on
    End = case M * M + 4 * Mf * Mf - 2 * M * E of X when X > 0.0 -> min(T, M - 2 * Mf - math:sqrt(X)); _ -> T end,
    case E > 2 * Mf andalso End > 1.0e-6 of
        true -> lists:sum([integral(F, A, B, 1.2) || {A, B} <- ends([?LOW, math:log(End)] ++ [math:log(E - 2 * Mf) || E - 2 * Mf < End])]);
        false -> 0.0
    end.

%% delta at the mass M; F(W) is the spectrum in the squared mass at the mass W, any norm. Option weight: a factor of the kernel for the ratio Q / S
-spec correction(float(), fun((float()) -> float()), map()) -> float().
correction(M, F, O) ->
    #{mf := Mf, energy := E} = parameters(O), G = maps:get(weight, O, fun(_) -> 1.0 end), Q = M * M,
    Real = lists:sum([integral(fun(U) -> D = math:exp(U), W = M + 2 * Mf + D, 2 * W * D * F(W) * G(Q / W / W) * kernel(W * W, Q, O) end, A, B, 1.2) || {A, B} <- pieces(M + 2 * Mf, [M + E || E > 2 * Mf] ++ [E + math:sqrt(E * E + Q - 4 * Mf * Mf) || E > 2 * Mf], O)]),
    Real / F(M) - case O of #{total := P} -> P(M); _ -> probability(M, O) end.

%% the same in leading logarithms
-spec leading(float(), fun((float()) -> float()), map()) -> float().
leading(M, F, O) ->
    #{mf := Mf, alpha := Al, top := Top, singlet := Sg} = P = parameters(O), Ml = maps:get(mlog, P, Mf), F0 = F(M), X0 = M * M / Top / Top, L = fun(W) -> Al / 2 / ?PI * (2 * math:log(W / Ml) - 1) end, L0 = L(M),
    P1 = fun(X) -> (1 + X * X) / (1 - X) end, R = fun(X) when Sg -> (1 - X) * (4 + 7 * X + 4 * X * X) / 3 / X + 2 * (1 + X) * math:log(X); (_) -> 0.0 end,
    % x = M^2 / W^2, dx = - 2 x dW / W; the plus prescription takes P(x) l(M)^2 F(M) away
    lists:sum([integral(fun(U) -> D = math:exp(U), W = M + D, X = M * M / W / W, Y = (W - M) * (W + M) / W / W, Lw = L(W), G = F(W) / X / F0,
                   2 * X * D / W * (2 / 3 * (1 + X * X) / Y * (Lw * Lw * G - L0 * L0) + Lw * Lw * R(X) * G) end, A, B, 1.2) || {A, B} <- pieces(M, [], O)])
        - 2 / 3 * L0 * L0 * integral(P1, 0.0, X0, 0.1).

%% from Low on up to the end of the spectrum in log(W - Low), cut around the resonance and at the masses More
pieces(Low, More, O) ->
    #{top := Top, mz := Mz, gz := G} = parameters(O),
    case Low < Top - 1.0e-6 of
        true -> ends([?LOW, math:log(Top - Low)] ++ [math:log(W - Low) || W <- More ++ [Mz + D * G || D <- [-8, -3.2, -1.6, -0.8, -0.4, 0, 0.4, 0.8, 1.6, 3.2, 8]], W > Low + 1.0e-6, W < Top]);
        false -> []
    end.

ends(L) -> P = lists:usort(L), lists:zip(lists:droplast(P), tl(P)).

integral(F, A, B, Step) -> N = max(1, ceil((B - A) / Step)), H = (B - A) / N, lists:sum([H / 2 * V * F(A + H * (J + (1 + T) / 2)) || J <- lists:seq(0, N - 1), {T, V} <- pq_top_gluon:legendre(10)]).

%% the lowest-order spectrum d sigma / d s of p p -> gamma, Z -> l- l+ (any norm) as a function of the mass; pdf: a file; collider: energy of both protons; low: its least mass
-spec spectrum(map()) -> fun((float()) -> float()).
spectrum(#{pdf := File} = O) ->
    #{mz := Mz, gz := Gz, sw2 := Sw, top := Top} = parameters(O), {E, Lo} = {maps:get(collider, O, 14000.0), maps:get(low, O, 10.0)}, Set = pq_pdf:load(File), G2 = Mz * Mz * Gz * Gz, Sc = math:sqrt(Sw * (1 - Sw)),
    Den = fun(S) -> (S - Mz * Mz) * (S - Mz * Mz) + G2 end,
    Sum = fun(M) -> S = M * M, D = Den(S),
              lists:sum([begin [A, B] = [-Q / S, Gq * Gl / D], ((A + B * (S - Mz * Mz)) * (A + B * (S - Mz * Mz)) + B * B * G2) * pq_pdf:luminosity(I, -I, S / E / E, M, Set) end
                         || {I, Q, T} <- [{1, -1 / 3, -0.5}, {2, 2 / 3, 0.5}, {3, -1 / 3, -0.5}, {4, 2 / 3, 0.5}, {5, -1 / 3, -0.5}], Gq <- [(T - Sw * Q) / Sc, -Sw * Q / Sc], Gl <- [(Sw - 0.5) / Sc, Sw / Sc]]) end,
    % smooth without the resonance's denominator
    T = list_to_tuple(pq_top_weak:spread(fun(M) -> {M, math:log(Sum(M) * Den(M * M))} end, [Lo + (Top - Lo) * J / 100 || J <- lists:seq(0, 100)])),
    fun(M) when M > Top; M < Lo -> 0.0; (M) -> math:exp(between(M, T)) / Den(M * M) end.

%% cubic polynomial through four equidistant nodes
between(X, T) ->
    N = tuple_size(T), {A, _} = element(1, T), {B, _} = element(N, T), I = max(1, min(N - 3, trunc((X - A) / (B - A) * (N - 1)))), P = [element(J, T) || J <- lists:seq(I, I + 3)],
    lists:sum([Y * lists:foldl(fun({Xj, _}, V) when Xj == Xi -> V; ({Xj, _}, V) -> V * (X - Xj) / (Xi - Xj) end, 1.0, P) || {Xi, Y} <- P]).

%% Z -> l- l+ f- f+ at rest. matrix: exact; first: only l- l+ radiates; equal: four equal leptons; {factor, a}: the factorized form of the paper with its parameter a.
%% #{probability => {relative to Z -> l- l+, error}, spectra => #{name => [probability per bin]}}, over the mass^2 of the named leptons divided by M^2, from 0 to 1
-spec decay(map()) -> #{probability := {float(), float()}, spectra := #{atom() => [float()]}}.
decay(O) ->
    #{mz := M, ml := Ml, mf := Mf, alpha := Al, energy := E, sw2 := Sw} = parameters(O), {N, C, Bins, Seed} = {maps:get(points, O, 100000), maps:get(copies, O, 8), maps:get(bins, O, 100), maps:get(seed, O, 1)},
    {K, A} = case maps:get(matrix, O, exact) of exact -> {0, 0.0}; first -> {1, 0.0}; equal -> {2, 0.0}; {factor, A0} -> {3, float(A0)} end, Self = self(),
    Pids = [spawn_link(fun() -> _ = rand:seed(exsss, {Seed, J, 1706}), {ok, {R, _}} = pq_nif:pair_decay_sum([M, Ml, Mf, Sw - 0.5, Sw, Al, A, E], K, Bins, [rand:uniform() || _ <- lists:seq(1, 5)], N), Self ! {self(), R} end) || J <- lists:seq(1, C)],
    [T | H] = columns([receive {Pid, R} -> [X / N || X <- R] end || Pid <- Pids]), Mean = [lists:sum(X) / C || X <- H],
    #{probability => pq_top_gluon:stat(T), spectra => maps:from_list([{Key, lists:sublist(Mean, 1 + I * Bins, Bins)} || {I, Key} <- lists:enumerate(0, [ll, ff, llf, lff, lf, lf_same])])}.

columns([[] | _]) -> [];
columns(L) -> [[hd(X) || X <- L] | columns([tl(X) || X <- L])].
