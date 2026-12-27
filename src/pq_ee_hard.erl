%% Hard photon radiation in polarised e+ e- and e- e- collisions at tree level: the cross sections of
%%   {pair, muon | tau | mass}  e- e+ -> f- f+ gamma      bhabha  e- e+ -> e- e+ gamma      moller  e- e- -> e- e- gamma
%%   higgs_z  H Z gamma      gamma_gamma  three photons      gamma_z  Z and two photons      z_z  Z Z gamma
%% with every photon's energy above omega (GeV, in the centre of mass).
%%
%% The electron mass is kept everywhere, in the spinors, the propagators and the phase space, so photons along a beam or a
%% final lepton need no special treatment, and the cross sections for equal helicities, which exist by the mass alone, come out
%% with the others. The amplitudes are pq_ee_line's and pq_ee_four's; here is the phase space,
%%   d Phi = omega d omega d cos(theta) / (2 (2 pi)^2)  |p*| d Omega* / (16 pi^2 M),   M^2 = s - 2 sqrt(s) omega
%% (one photon and a pair of mass M, the overall azimuth integrated), sampled with an additive lattice in five variables, one of
%% them the choice of the channel. Each copy of the lattice has its own random shift; the spread of the copies is the error.
%%   omega       d omega / omega, and the peaks at the end of the spectrum and at M = mz
%%   theta       cos = tanh(y) / beta: flat in y for photons along the beams
%%   Omega*      around either beam (exchange in t) or around the photon (radiation from the final leptons)
%% Equal photons are ordered by a weight of their transverse momenta, so that the sampled one is the one near the beam.
%%
%% cos_max: every final lepton within |cos theta| < cos_max (pair, bhabha, moller); at least two photons (gamma_gamma); the Z and at
%% least one photon (gamma_z); not used by higgs_z and z_z. Compared with SANC, CalcHEP and WHIZARD in comparison/ee.
%% No soft or virtual photons: the cross sections grow with log(1 / omega).
-module(pq_ee_hard).
-export([total/4, helicity_totals/3, parameters/0]).

-type process() :: {pair, muon | tau | float()} | {exchange, muon | antimuon} | bhabha | moller | higgs_z | gamma_gamma | gamma_z | z_z.
-type estimate() :: {float(), float()}.                                 % value and standard error, pb
-type helicities() :: #{'--' := estimate(), '-+' := estimate(), '+-' := estimate(), '++' := estimate()}.
-export_type([process/0, estimate/0, helicities/0]).

-define(PI, 3.141592653589793).
-define(GEV2_PB, 3.8937937e8).

%% pq_ee_born's parameters and the electron's mass
-spec parameters() -> map().
parameters() -> (pq_ee_born:parameters())#{me => 0.51099895e-3}.

%% options: omega (GeV, required), cos_max (default 1), points per copy (default 20000), copies (default 8, run in parallel),
%% seed (default 1), parameters, backend (auto, the default: Rust if its library is there, else Erlang; or rust, erlang)
-spec total(process(), number(), {number(), number()}, map()) -> estimate().
total(Proc, E, {P1, P2}, Opts) when abs(P1) =< 1, abs(P2) =< 1 ->
    #{'--' := {A, Da}, '-+' := {B, Db}, '+-' := {C, Dc}, '++' := {D, Dd}} = helicity_totals(Proc, E, Opts),
    W = [(1 - P1) * (1 - P2) / 4, (1 - P1) * (1 + P2) / 4, (1 + P1) * (1 - P2) / 4, (1 + P1) * (1 + P2) / 4],
    % the four errors come from the same points: added, not in quadrature
    {lists:sum(lists:zipwith(fun(X, Y) -> X * Y end, W, [A, B, C, D])), lists:sum(lists:zipwith(fun(X, Y) -> X * Y end, W, [Da, Db, Dc, Dd]))}.

-spec helicity_totals(process(), number(), map()) -> helicities().
helicity_totals(Process, E, Opts0) ->
    P = maps:get(parameters, Opts0, parameters()), W0 = maps:get(omega, Opts0), Rs = float(E),
    {Proc, Opts, Mass} =
        case Process of
            {pair, L} -> M = lepton(L), {pair, Opts0#{mf => M}, 2 * M};
            {exchange, Mu} -> M = maps:get(mmu, P, lepton(muon)), {case Mu of muon -> exchange; antimuon -> anti_exchange end, Opts0#{mf => M}, maps:get(me, P) + M};
            higgs_z -> {higgs_z, Opts0, maps:get(mh, P) + maps:get(mz, P)};
            z_z -> {z_z, Opts0, 2 * maps:get(mz, P)};
            gamma_z -> {gamma_z, Opts0, maps:get(mz, P)};
            _ -> {Process, Opts0, 2 * maps:get(me, P)}
        end,
    is_number(W0) andalso W0 > 0 andalso 2 * W0 < Rs - Mass * Mass / Rs orelse error({pq_ee_hard, {omega, W0}}),
    C = maps:get(cos_max, Opts, 1.0), C > 0 andalso C =< 1 orelse error({pq_ee_hard, {cos_max, C}}),
    C < 1 orelse not lists:member(Proc, [bhabha, moller, gamma_gamma, exchange, anti_exchange]) orelse error({pq_ee_hard, {divergent_without_cut, Proc}}),
    N = maps:get(points, Opts, 20000), R = maps:get(copies, Opts, 8), Seed = maps:get(seed, Opts, 1), Self = self(),
    Pids = [spawn_link(fun() -> _ = rand:seed(exsss, {Seed, J, 7919}), Self ! {self(), copy(Proc, Rs, P, Opts#{cos_max => C}, N)} end)
            || J <- lists:seq(1, R)],
    Vs = [receive {Pid, V} -> V end || Pid <- Pids],
    maps:from_list([{K, stat([element(I, V) || V <- Vs])} || {K, I} <- [{'--', 1}, {'-+', 2}, {'+-', 3}, {'++', 4}]]).

stat(L) -> N = length(L), M = lists:sum(L) / N, {M, math:sqrt(lists:sum([(X - M) * (X - M) || X <- L]) / N / max(1, N - 1))}.

lepton(muon) -> 0.1056583745;
lepton(tau) -> 1.77686;
lepton(M) when is_number(M) -> M.

copy(Proc, Rs, P, Opts, N) ->
    Sh = [rand:uniform() || _ <- [1, 2, 3, 4, 5]], G = 1.1347241384015194, A = [math:pow(G, -J) || J <- [1, 2, 3, 4, 5]],
    Slow = fun() -> loop(N, Sh, A, fun(U) -> point(Proc, Rs, P, Opts, U) end, {0.0, 0.0, 0.0, 0.0}, N) end,
    case maps:get(backend, Opts, auto) of
        erlang -> Slow();
        B when B =:= auto; B =:= rust ->
            {L, R, Sw} = pq_ee_born:couplings(maps:remove(me, P)), #{alpha := Al, mz := Mz, mh := Mh, gz := Gz, me := Me, omega := W, cos_max := C} = maps:merge(P, Opts),
            V = [float(X) || X <- [Rs, Al, Mz, Mh, Gz, Me, maps:get(mf, Opts, Me), L, R, Sw, W, C]],
            try native(index(Proc), V, Sh, N, [0.0, 0.0, 0.0, 0.0])
            of S -> list_to_tuple([X / N || X <- S])
            catch error:nif_not_loaded when B =:= auto -> Slow()
            end
    end.

%% the same points and formulas in Rust (native/pq_nif/src/eehard.rs), in calls of about a second at most
native(_, _, _, 0, S) -> S;
native(I, V, Sh, N, S) ->
    K = min(N, 500000), {ok, {S1, Sh1}} = pq_nif:ee_hard_sum(I, V, Sh, K), native(I, V, Sh1, N - K, lists:zipwith(fun(X, Y) -> X + Y end, S, S1)).
index(Proc) -> maps:get(Proc, #{pair => 0, bhabha => 1, moller => 2, higgs_z => 3, z_z => 4, gamma_z => 5, gamma_gamma => 6, exchange => 7, anti_exchange => 8}).

loop(0, _, _, _, {A, B, C, D}, N) -> {A / N, B / N, C / N, D / N};
loop(J, [U1, U2, U3, U4, U5], [A1, A2, A3, A4, A5] = A, F, {S1, S2, S3, S4}, N) ->
    X = [fr(U1 + A1), fr(U2 + A2), fr(U3 + A3), fr(U4 + A4), fr(U5 + A5)], {W, {T1, T2, T3, T4}} = F(X),
    loop(J - 1, X, A, F, {S1 + W * T1, S2 + W * T2, S3 + W * T3, S4 + W * T4}, N).
fr(X) when X >= 1 -> X - 1;
fr(X) -> X.

-define(ZERO, {0.0, {0.0, 0.0, 0.0, 0.0}}).

%% one point: {weight, the four squared amplitudes}
point(Proc, Rs, P, Opts, U) when Proc =:= pair; Proc =:= bhabha; Proc =:= moller; Proc =:= exchange; Proc =:= anti_exchange -> four(Proc, Rs, P, Opts, U);
point(Proc, Rs, #{alpha := Al, mz := Mz, mh := Mh} = Par, Opts, [U1, U2, U3, U4, U5]) ->
    Me = maps:get(me, Par), S = Rs * Rs, E = Rs / 2, Pe = math:sqrt(E * E - Me * Me), Be = Pe / E,
    {Ma, Mb} = case Proc of higgs_z -> {Mz, Mh}; z_z -> {Mz, Mz}; gamma_z -> {0.0, Mz}; gamma_gamma -> {0.0, 0.0} end,
    W0 = maps:get(omega, Opts), W1 = E - (Ma + Mb) * (Ma + Mb) / (4 * E),
    % omega: d omega / omega and d omega / (W1 - omega + d) half each
    % (for a second photon the end of the first one's spectrum is its own soft peak)
    Dl = case Ma == 0 of true -> W0; false -> 0.02 * W1 end, La = math:log(W1 / W0), Lb = math:log((W1 - W0 + Dl) / Dl),
    W = if U1 < 0.5 -> W0 * math:exp(2 * U1 * La); true -> W1 + Dl - Dl * math:exp((2 * U1 - 1) * Lb) end,
    Jw = 1 / (0.5 / (W * La) + 0.5 / ((W1 + Dl - W) * Lb)),
    Y = math:log((1 + Be) * E / Me), Eta = Y * (2 * U2 - 1), C = math:tanh(Eta) / Be, OneM = 2 / (1 + math:exp(2 * Eta)), OneP = 2 / (1 + math:exp(-2 * Eta)),
    Jc = OneM * OneP / Be * 2 * Y, D = Me * Me / (E * E * (1 + Be)),
    Si = math:sqrt(max(0.0, (OneM - C * D) * (OneP + C * D))),
    K1 = {W, W * Si, 0.0, W * C}, PK1 = W * E * OneM, PK2 = W * E * OneP,
    % recoil system
    M2 = S - 2 * Rs * W, M = math:sqrt(M2), {Q0, Qx, _, Qz} = Q = {Rs - W, -W * Si, 0.0, -W * C},
    Ea = (M2 + Ma * Ma - Mb * Mb) / (2 * M), Pa = math:sqrt(max(0.0, Ea * Ea - Ma * Ma)),
    % beams in its rest frame: direction and energy
    [{B1x, B1z}, {B2x, B2z}] =
        [begin Bz = Sg * Pe, G = (E * Q0 - Bz * Qz) / M, F = (E + G) / (Q0 + M), X = -F * Qx, Z = Bz - F * Qz, Nn = math:sqrt(X * X + Z * Z), {X / Nn, Z / Nn} end || Sg <- [1, -1]],
    % polar angle around either beam, density 1/(a - c)
    Aa = case Proc of
             higgs_z -> 1.0e6;
             z_z -> Ea / Pa;
             _ -> 1 + 1.0e-10
         end,
    Ll = math:log((Aa + 1) / (Aa - 1)), H = fun(Cc) -> 1 / (2 * ?PI * Ll * (Aa - Cc)) end,
    V = (Aa + 1) * math:exp(-U3 * Ll), Cs = Aa - V, Ss = math:sqrt(max(0.0, (V - (Aa - 1)) * (1 + Cs))), Ph = 2 * ?PI * U4,
    {Bx, Bz1} = if U5 < 0.5 -> {B1x, B1z}; true -> {B2x, B2z} end,
    % axes: e3 = b, e1 = y, e2 = b x y
    Sc = Ss * math:cos(Ph), Ssn = Ss * math:sin(Ph), Nx = Cs * Bx - Ssn * Bz1, Ny = Sc, Nz = Cs * Bz1 + Ssn * Bx,
    Den = 0.5 * H(Nx * B1x + Nz * B1z) + 0.5 * H(Nx * B2x + Nz * B2z),
    Kb = {Eb, _, _, _} = boost(Q, M, {Ea, Pa * Nx, Pa * Ny, Pa * Nz}), Kc = sub(Q, Kb),
    if Ma == 0, Eb < W0 -> ?ZERO;
       Mb == 0, element(1, Kc) < W0 -> ?ZERO;
       true ->
           {Cut, Sym} = weight(Proc, K1, Kb, Kc, Opts),
           if Cut == 0 -> ?ZERO;
              true ->
                  Ee = 4 * ?PI * Al,
                  Flux = 1 / (2 * S * Be), Ps = W / (2 * math:pow(2 * ?PI, 2)) * Pa / (16 * ?PI * ?PI * M),
                  Wt = Cut * Sym * ?GEV2_PB * Flux * Ps * Jw * Jc / Den,
                  {L, R, Sw} = pq_ee_born:couplings(maps:remove(me, Par)),
                  Ph1 = {K1, -2 * PK1, -2 * PK2, {-1.0, -1.0}, pols(K1, 0.0)}, El = {E, Me},
                  case Proc of
                      higgs_z ->
                          F = Ee * Mz * Mz / (Sw * (1 - Sw)) / ((M2 - Mz * Mz) * (M2 - Mz * Mz) + Mz * Mz * maps:get(gz, Par) * maps:get(gz, Par)),
                          {Wt * F * Ee * Ee, pq_ee_line:higgs_z(El, Ph1, {Kb, 0.0, 0.0, {L, R}, pols(Kb, Mz)})};
                      _ ->
                          {Wt * Ee * Ee * Ee, pq_ee_line:three(El, {Ph1, boson(Kb, Ma, E, Pe, {L, R}), boson(Kc, Mb, E, Pe, {L, R})})}
                  end
           end
    end.

boson(K, M, E, Pe, _) when M == 0 -> {A, B} = pk(K, E, Pe), {K, -2 * A, -2 * B, {-1.0, -1.0}, pols(K, 0.0)};
boson({T, _, _, Z} = K, M, E, Pe, G) -> {K, M * M - 2 * (E * T - Pe * Z), M * M - 2 * (E * T + Pe * Z), G, pols(K, M)}.

%% p1.k and p2.k of a photon without cancellation
pk({T, X, Y, Z}, E, Pe) ->
    T2 = X * X + Y * Y, D = (E - Pe) * T, {Mi, Pl} = if Z > 0 -> {T2 / (T + Z), T + Z}; true -> {T - Z, T2 / (T - Z)} end,
    {Pe * Mi + D, Pe * Pl + D}.

weight(higgs_z, _, _, _, _) -> {1.0, 1.0};
weight(z_z, _, _, _, _) -> {1.0, 0.5};
weight(gamma_z, K1, Kb, Kz, #{cos_max := Cm}) ->
    case Cm >= 1 orelse (cut(Kz, Cm) andalso (cut(K1, Cm) orelse cut(Kb, Cm))) of
        true -> A = kt2(K1), B = kt2(Kb), {B / (A + B), 1.0};
        false -> {0, 0}
    end;
weight(gamma_gamma, K1, Kb, Kc, #{cos_max := Cm}) ->
    case length([1 || {T, _, _, Z} <- [K1, Kb, Kc], abs(Z) < Cm * T]) of
        N when N < 2 -> {0, 0};
        _ -> A = 1 / kt2(K1), {A / (A + 1 / kt2(Kb) + 1 / kt2(Kc)), 0.5}
    end.
kt2({_, X, Y, _}) -> X * X + Y * Y + 1.0e-300.

%% from the rest frame of Q (mass M) to the frame where it is Q
boost({Q0, Qx, Qy, Qz}, M, {T, X, Y, Z}) ->
    Qp = Qx * X + Qy * Y + Qz * Z, T1 = (Q0 * T + Qp) / M, F = (T + T1) / (Q0 + M), {T1, X + F * Qx, Y + F * Qy, Z + F * Qz}.
sub({A, B, C, D}, {A1, B1, C1, D1}) -> {A - A1, B - B1, C - C1, D - D1}.

%% real polarisation vectors of a boson
pols({T, X, Y, Z}, M) ->
    Pt = math:sqrt(X * X + Y * Y), P = math:sqrt(X * X + Y * Y + Z * Z),
    {Cp, Sp} = if Pt > 0 -> {X / Pt, Y / Pt}; true -> {1.0, 0.0} end, C = Z / P, S = Pt / P,
    Tr = [{0.0, C * Cp, C * Sp, -S}, {0.0, -Sp, Cp, 0.0}],
    if M == 0 -> Tr; true -> F = T / (M * P), [{P / M, F * X, F * Y, F * Z} | Tr] end.

%% four leptons and a photon: the photon near a beam (a) or near a final lepton (b), and for Bhabha scattering a photon at any
%% angle against a light e- e+ pair from a virtual photon (c), which has a logarithm of its own; all on the same variables
four(Proc, Rs, #{alpha := Al, mz := Mz, gz := Gz, me := Me} = Par, Opts, [U1, U2, U3, U4, U5]) ->
    % the masses of the second beam and of the final leptons; the beams have the same momentum Pe, and the energies E and E2
    Ex = Proc =:= exchange orelse Proc =:= anti_exchange, Mb = if Ex -> maps:get(mf, Opts); true -> Me end,
    {M3, M4} = case Proc of pair -> Mf = maps:get(mf, Opts), {Mf, Mf}; _ -> {Me, Mb} end, Cm = maps:get(cos_max, Opts, 1.0),
    S = Rs * Rs, De = (Mb * Mb - Me * Me) / Rs, E = (Rs - De) / 2, E2 = E + De, Pe = math:sqrt(E * E - Me * Me), Be = Pe / E,
    W0 = maps:get(omega, Opts), M2a = (M3 + M4) * (M3 + M4), W1 = (S - M2a) / (2 * Rs),
    Fc = case Proc of bhabha -> 0.2; _ -> 0.0 end, Fa = (1 - Fc) / 2,
    {Chan, V1} = if U1 < Fa -> {a, U1 / Fa}; U1 < 2 * Fa -> {b, U1 / Fa - 1}; true -> {c, (U1 - 2 * Fa) / Fc} end,
    % omega: d omega / omega, d M^2 / M^2, the Z peak, flat; weights per channel
    La = math:log(W1 / W0), M2b = S - 2 * Rs * W0, Lb = math:log(M2b / M2a),
    T1 = math:atan((M2a - Mz * Mz) / (Mz * Gz)), T2 = math:atan((M2b - Mz * Mz) / (Mz * Gz)),
    {Q1, Q2, Q3, Q4} = case {Proc, Chan} of {pair, a} -> {0.35, 0.3, 0.3, 0.05}; {_, a} -> {0.7, 0.0, 0.15, 0.15}; {_, b} -> {0.7, 0.0, 0.0, 0.3}; {_, c} -> {0.0, 1.0, 0.0, 0.0} end,
    Vw = fun(X) -> {X, max(M2a * (1 + 1.0e-9), S - 2 * Rs * X)} end,
    {W, M2} = if V1 < Q1 -> Vw(W0 * math:exp(V1 / Q1 * La));
           % the mass itself is sampled: near the threshold s - 2 sqrt(s) omega has lost it
           V1 < Q1 + Q2 -> X2 = M2a * max(1 + 1.0e-9, math:exp((V1 - Q1) / Q2 * Lb)), {(S - X2) / (2 * Rs), X2};
           V1 < Q1 + Q2 + Q3 -> Vw((S - Mz * Mz - Mz * Gz * math:tan(T1 + (V1 - Q1 - Q2) / Q3 * (T2 - T1))) / (2 * Rs));
           true -> Vw(W0 + (V1 - Q1 - Q2 - Q3) / Q4 * (W1 - W0)) end,
    M = math:sqrt(M2),
    Rho = fun({A1, A2, A3, A4}) -> A1 / (W * La) + 2 * Rs * (A2 / (M2 * Lb) + A3 * Mz * Gz / (((M2 - Mz * Mz) * (M2 - Mz * Mz) + Mz * Mz * Gz * Gz) * (T2 - T1))) + A4 / (W1 - W0) end,
    RhoA = Rho(case Proc of pair -> {0.35, 0.3, 0.3, 0.05}; _ -> {0.7, 0.0, 0.15, 0.15} end), RhoB = Rho({0.7, 0.0, 0.0, 0.3}), RhoC = Rho({0.0, 1.0, 0.0, 0.0}),
    % the photon's polar angle: collinear to the beams, or as the final leptons
    Yy = math:log((1 + Be) * E / Me), D = Me * Me / (E * E * (1 + Be)),
    Bo = W / (Rs - W), Ca = max(0.05, (Cm - Bo) / (1 - Cm * Bo)),         % the cut seen from the pair's rest frame
    Kc = {case Proc of pair -> flat; _ -> both end, Cm},
    {Ka1, Ka2} = case Proc of pair -> {{flat, Ca}, {flat, Ca}}; moller -> {{both, Ca}, {both, Ca}}; _ -> {{forward, Ca}, {backward, Ca}} end,
    {C, OneM, OneP} =
        case Chan of
            a -> Eta = Yy * (2 * U2 - 1), {math:tanh(Eta) / Be, 2 / (1 + math:exp(2 * Eta)), 2 / (1 + math:exp(-2 * Eta))};
            _ -> C0 = case Chan of b -> ang(Kc, U2); c -> 2 * U2 - 1 end, {C0, 1 - Be * C0, 1 + Be * C0}
        end,
    HcA = Be / (OneM * OneP * 2 * Yy), HcB = dens(Kc, C),
    Si = math:sqrt(max(0.0, (OneM - C * D) * (OneP + C * D))),
    K = {W, W * Si, 0.0, W * C}, {Q0, Qx, _, Qz} = Q = {Rs - W, -W * Si, 0.0, -W * C},
    % the pair's energies E3, E4 and momentum Ps, and the velocity B3 of the lighter one, the electron
    Dm = (M4 * M4 - M3 * M3) / M, E3 = (M - Dm) / 2, Ps = math:sqrt(max(0.0, (M2 - M2a) * (M2 - (M3 - M4) * (M3 - M4)))) / (2 * M), Bs = Ps / E3,
    % axes in the pair's rest frame: the beam direction (bisector) and the photon
    [N1, N2, Ng] = [begin G = (T * Q0 - X * Qx - Z * Qz) / M, F = (T + G) / (Q0 + M), X1 = X - F * Qx, Z1 = Z - F * Qz, Nn = math:sqrt(X1 * X1 + Z1 * Z1), {X1 / Nn, Z1 / Nn} end
                    || {T, X, Z} <- [{E, 0.0, Pe}, {E2, 0.0, -Pe}, {W, W * Si, W * C}]],
    Yf = math:log((1 + Bs) * E3 / M3),
    Ph = 2 * ?PI * U4,
    {{Ax, Az}, Cs, Ss, G3, G4} =
        case Chan of
            c -> Cc = 2 * U3 - 1, {N1, Cc, math:sqrt(1 - Cc * Cc), none, none};
            a -> {Nx0, Kx} = if U5 < 0.5 -> {N1, Ka1}; true -> {N2, Ka2} end, Cc = ang(Kx, U3), {Nx0, Cc, math:sqrt(max(0.0, 1 - Cc * Cc)), none, none};
            b -> Et = Yf * (2 * U3 - 1), Cc = math:tanh(Et) / Bs, Om = 2 / (1 + math:exp(2 * Et)), Op = 2 / (1 + math:exp(-2 * Et)),
                 Df = M3 * M3 / (E3 * E3 * (1 + Bs)), {Ng, Cc, math:sqrt(max(0.0, (Om - Cc * Df) * (Op + Cc * Df))), Om, Op}
        end,
    Sc = Ss * math:cos(Ph), Sn = Ss * math:sin(Ph), Nx = Cs * Ax - Sn * Az, Ny = Sc, Nz = Cs * Az + Sn * Ax,
    Dot = fun({X, Z}) -> Nx * X + Nz * Z end,
    {O3, O4} = case G3 of none -> Cg = Dot(Ng), {1 - Bs * Cg, 1 + Bs * Cg}; _ -> {G3, G4} end,
    Den = Fc * RhoC * 0.5 / (4 * ?PI) + Fa * RhoA * HcA * 0.5 * (dens(Ka1, Dot(N1)) + dens(Ka2, Dot(N2))) / (2 * ?PI) + Fa * RhoB * HcB * Bs / (O3 * O4 * 2 * Yf * 2 * ?PI),
    P3 = boost(Q, M, {E3, Ps * Nx, Ps * Ny, Ps * Nz}), P4 = sub(Q, P3),
    case cut(P3, Cm) andalso cut(P4, Cm) andalso Ss > 0 of
        false -> ?ZERO;
        true ->
            Wg = (S - M2) / (2 * M), Ee = 4 * ?PI * Al,
            Wt = ?GEV2_PB / (4 * Rs * Pe) * W / (2 * math:pow(2 * ?PI, 2)) * (2 * Ps / M) / (32 * ?PI * ?PI) / Den * Ee * Ee * Ee * (case Proc of moller -> 0.5; _ -> 1.0 end),
            {L, R, _} = pq_ee_born:couplings(maps:remove(me, Par)),
            {Wt, pq_ee_four:squared(Proc, {{{E, 0.0, 0.0, Pe}, Me, W * E * OneM}, {{E2, 0.0, 0.0, -Pe}, Mb, W * (E * OneP + De)},
                                           {P3, M3, Wg * E3 * O3}, {P4, M4, Wg * (E3 * O4 + Dm)}, {K, pols(K, 0.0)}},
                                    #{couplings => {L, R}, mz => Mz, gz => Gz})}
    end.
cut(_, Cm) when Cm >= 1 -> true;
cut({_, X, Y, Z}, Cm) -> Z * Z < Cm * Cm * (X * X + Y * Y + Z * Z).

%% distributions of a cosine: flat, or the exchange in t: 1/(1 - c)^2 (forward, backward, or their sum) on |c| < Cm, nine tenths,
%% and 1/(a - c)^2 or its mirror image on the whole range, one tenth
-define(A, 1.06).
-define(IN, 0.92).
ang({flat, _}, U) -> 2 * U - 1;
ang({K, Cm}, U) when U < ?IN -> inner(K, Cm, U / ?IN);
ang({K, _}, U) -> outer(K, (U - ?IN) / (1 - ?IN)).
inner(forward, Cm, U) -> 1 - 1 / (1 / (1 + Cm) + U * (1 / (1 - Cm) - 1 / (1 + Cm)));
inner(backward, Cm, U) -> -inner(forward, Cm, U);
inner(both, Cm, U) -> X = (2 * U - 1) * 2 * Cm / (1 - Cm * Cm), X / (1 + math:sqrt(1 + X * X)).
outer(forward, U) -> ?A - 1 / (1 / (?A + 1) + U * (1 / (?A - 1) - 1 / (?A + 1)));
outer(backward, U) -> -outer(forward, U);
outer(both, U) when U < 0.5 -> outer(forward, 2 * U);
outer(both, U) -> -outer(forward, 2 * U - 1).
dens({flat, _}, _) -> 0.5;
dens({K, Cm}, C) -> (if abs(C) < Cm -> ?IN * din(K, Cm, C); true -> 0.0 end) + (1 - ?IN) * dout(K, C).
din(forward, Cm, C) -> (1 - Cm * Cm) / (2 * Cm) / ((1 - C) * (1 - C));
din(backward, Cm, C) -> din(forward, Cm, -C);
din(both, Cm, C) -> (din(forward, Cm, C) + din(forward, Cm, -C)) / 2.
dout(forward, C) -> (?A * ?A - 1) / 2 / ((?A - C) * (?A - C));
dout(backward, C) -> dout(forward, -C);
dout(both, C) -> (dout(forward, C) + dout(forward, -C)) / 2.
