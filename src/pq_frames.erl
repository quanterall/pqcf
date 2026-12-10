%% Reference frames and the Earth's orientation (request from satellite-swarm-eagents; phases G1-G3): rotations, the
%% Earth rotation angle, sidereal time, precession (IAU 1976 and IAU 2006), nutation (IAU 2000A_R06, from the IERS
%% tables in priv/iers), frame bias, polar motion, and the full transformation from the GCRS to the ITRS
%% (equinox-based), with a reader for the IERS Earth orientation data.
%%
%% Sources: G. Petit, B. Luzum (eds.), IERS Conventions (2010), IERS Technical Note 36, chapter 5
%% (https://iers-conventions.obspm.fr); N. Capitaine, P. T. Wallace, J. Chapront, Astron. Astrophys. 412 (2003) 567
%% (P03 precession); J. H. Lieske et al., Astron. Astrophys. 58 (1977) 1 (IAU 1976 precession).
%%
%% Dates are two-part Julian dates {D1, D2} (as in SOFA: the sum is the date, the split keeps precision);
%% t = (TT - J2000) / 36525 Julian centuries. Matrices are {{a11, a12, a13}, {..}, {..}} acting on column vectors.
%% Angles in radians unless stated; the polynomial coefficients are exported exactly (coefficients/0) for the
%% Lean certificates, which check them against the published tables digit by digit.
-module(pq_frames).
-export([r1/1, r2/1, r3/1, mmul/2, mmul/1, transpose/1, mvec/2,
         era/2, gmst06/4, gst06/4, centuries/2, obliquity06/1,
         prec76/1, prec06/1, bias06/0, fundamental_arguments/1, nut06a/1, nut06a/2, ee06/2,
         nutation_matrix/3, polar_motion/3, gcrs_to_itrs/5,
         read_eop/1, eop_at/2, coefficients/0]).

-define(AS2R, 4.848136811095359935899141e-6).   % arcseconds to radians
-define(TURN, 6.283185307179586476925287).
-define(J2000, 2451545.0).

%%% Rotations (active rotations of the frame, as in SOFA: R1(a) rotates the axes about x by a)

r1(A) -> C = math:cos(A), S = math:sin(A), {{1.0, 0.0, 0.0}, {0.0, C, S}, {0.0, -S, C}}.
r2(A) -> C = math:cos(A), S = math:sin(A), {{C, 0.0, -S}, {0.0, 1.0, 0.0}, {S, 0.0, C}}.
r3(A) -> C = math:cos(A), S = math:sin(A), {{C, S, 0.0}, {-S, C, 0.0}, {0.0, 0.0, 1.0}}.

mmul(A, B) ->
    Bt = transpose(B),
    list_to_tuple([list_to_tuple([dot(element(I, A), element(J, Bt)) || J <- [1, 2, 3]]) || I <- [1, 2, 3]]).
mmul([M]) -> M;
mmul([M | Ms]) -> mmul(M, mmul(Ms)).

transpose({{A, B, C}, {D, E, F}, {G, H, I}}) -> {{A, D, G}, {B, E, H}, {C, F, I}}.
mvec(M, {X, Y, Z}) -> list_to_tuple([dot(element(I, M), {X, Y, Z}) || I <- [1, 2, 3]]).
dot({A, B, C}, {X, Y, Z}) -> A * X + B * Y + C * Z.

%%% Time

centuries(D1, D2) -> ((D1 - ?J2000) + D2) / 36525.0.

%% the Earth rotation angle (IERS 2010, 5.15): 2 pi (0.7790572732640 + 1.00273781191135448 Tu), Tu = JD(UT1) - J2000,
%% evaluated as SOFA's era00 does (the fractional day first, for precision)
era(D1, D2) ->
    {Da, Db} = case D1 < D2 of true -> {D1, D2}; false -> {D2, D1} end,
    T = Da + (Db - ?J2000),
    F = frac(Da) + frac(Db),
    norm_angle(?TURN * (F + 0.7790572732640 + 0.00273781191135448 * T)).

%% Greenwich mean sidereal time, IAU 2006 (IERS 2010, 5.32): ERA + polynomial (arcseconds) in TT centuries
gmst06(Ut1a, Ut1b, Tta, Ttb) ->
    T = centuries(Tta, Ttb),
    norm_angle(era(Ut1a, Ut1b) + poly(gmst_poly(), T) * ?AS2R).

%% Greenwich apparent sidereal time: GMST + the equation of the equinoxes (with the complementary terms, table 5.2e)
gst06(Ut1a, Ut1b, Tta, Ttb) ->
    T = centuries(Tta, Ttb),
    {Dpsi, _} = nut06a(T),
    norm_angle(gmst06(Ut1a, Ut1b, Tta, Ttb) + ee06(T, Dpsi)).

%% the mean obliquity of the ecliptic, IAU 2006 (IERS 2010, 5.39), radians
obliquity06(T) -> poly(obliquity_poly(), T) * ?AS2R.

%%% Precession

%% IAU 1976 (Lieske et al. 1977) from J2000 to t: P = R3(-z) R2(theta) R3(-zeta)
prec76(T) ->
    [Zeta, Z, Theta] = [poly(C, T) * ?AS2R || C <- [zeta76(), z76(), theta76()]],
    mmul([r3(-Z), r2(Theta), r3(-Zeta)]).

%% IAU 2006 (P03, IERS 2010, 5.40): the same form with zeta_A, z_A, theta_A
prec06(T) ->
    [Zeta, Z, Theta] = [poly(C, T) * ?AS2R || C <- [zeta06(), z06(), theta06()]],
    mmul([r3(-Z), r2(Theta), r3(-Zeta)]).

%% the frame bias (IERS 2010, 5.21 with eta0, xi0, dalpha0): B = R1(-eta0) R2(xi0) R3(dalpha0)
bias06() ->
    Xi0 = -0.0166170 * ?AS2R, Eta0 = -0.0068192 * ?AS2R, Da0 = -0.0146 * ?AS2R,
    mmul([r1(-Eta0), r2(Xi0), r3(Da0)]).

%%% Nutation, IAU 2000A_R06 from the IERS tables

%% the 14 fundamental arguments (IERS 2010, 5.43 and 5.44), radians: l, l', F, D, Om, then L_Me .. L_Ne, p_A
fundamental_arguments(T) ->
    Del = [norm_angle(poly(C, T) * ?AS2R) || C <- delaunay()],
    Pl = [norm_angle(A + B * T) || {A, B} <- planetary()],
    Pa = 0.02438175 * T + 0.00000538691 * T * T,
    Del ++ Pl ++ [Pa].

%% {dpsi, deps} in radians at t; Opts #{terms => K} keeps the K largest j = 0 terms of each series (an IAU 2000B-like
%% truncation, for speed; accuracy then about a milliarcsecond)
nut06a(T) -> nut06a(T, #{}).
nut06a(T, Opts) ->
    #{dpsi := {A0, A1}, deps := {B0, B1}} = tables(),
    Args = list_to_tuple(fundamental_arguments(T)),
    Arg = fun(Ms) -> lists:sum([M * element(I, Args) || {I, M} <- Ms]) end,
    K = maps:get(terms, Opts, all),
    Take = fun(L) when K =:= all -> L; (L) -> lists:sublist(L, K) end,
    % dpsi: A sin + A'' cos (table 5.3a's columns A, A''); deps: B'' sin + B cos (table 5.3b lists B'' first); so
    % both are first column times sin plus second times cos; the j = 1 blocks times t
    Sum = fun(Terms, _Kind) -> lists:sum([S * math:sin(Arg(Ms)) + C * math:cos(Arg(Ms)) || {S, C, Ms} <- Terms]) end,
    Mu = 1.0e-6 * ?AS2R,
    Dpsi = Mu * (Sum(Take(A0), psi) + T * Sum(case K of all -> A1; _ -> [] end, psi)),
    Deps = Mu * (Sum(Take(B0), eps) + T * Sum(case K of all -> B1; _ -> [] end, eps)),
    {Dpsi, Deps}.

%% the equation of the equinoxes (IAU 2006 / 2000A_R06): dpsi cos(eps_A) + the complementary terms of table 5.2e
ee06(T, Dpsi) ->
    #{ee := {C0, C1}} = tables(),
    Args = list_to_tuple(fundamental_arguments(T)),
    Arg = fun(Ms) -> lists:sum([M * element(I, Args) || {I, M} <- Ms]) end,
    Ct = lists:sum([S * math:sin(Arg(Ms)) + C * math:cos(Arg(Ms)) || {S, C, Ms} <- C0]) +
         T * lists:sum([S * math:sin(Arg(Ms)) + C * math:cos(Arg(Ms)) || {S, C, Ms} <- C1]),
    Dpsi * math:cos(obliquity06(T)) + Ct * 1.0e-6 * ?AS2R.

%% the nutation matrix N = R1(-(eps_A + deps)) R3(-dpsi) R1(eps_A)
nutation_matrix(EpsA, Dpsi, Deps) -> mmul([r1(-(EpsA + Deps)), r3(-Dpsi), r1(EpsA)]).

%% polar motion W = R3(-s') R2(xp) R1(yp), xp and yp in radians, s' = -47 microarcseconds t (IERS 2010, 5.13)
polar_motion(Xp, Yp, T) ->
    Sp = -47.0e-6 * ?AS2R * T,
    mmul([r3(-Sp), r2(Xp), r1(Yp)]).

%% the matrix from the GCRS to the ITRS, equinox-based: W R3(GST) N P B (IERS 2010, 5.5 with 5.21-5.31);
%% Ut1 and Tt two-part dates, Xp and Yp the pole coordinates in radians
gcrs_to_itrs({Ut1a, Ut1b}, {Tta, Ttb}, Xp, Yp, _Opts) ->
    T = centuries(Tta, Ttb),
    EpsA = obliquity06(T),
    {Dpsi, Deps} = nut06a(T),
    Gst = norm_angle(gmst06(Ut1a, Ut1b, Tta, Ttb) + ee06(T, Dpsi)),
    mmul([polar_motion(Xp, Yp, T), r3(Gst), nutation_matrix(EpsA, Dpsi, Deps), prec06(T), bias06()]).

%%% The IERS Earth orientation data (finals.all / finals2000A format, fixed columns)

%% #{Mjd => {Xp, Yp, Ut1MinusUtc}}: the pole in arcseconds, UT1 - UTC in seconds (Bulletin A values; rows without
%% them are skipped)
read_eop(File) ->
    {ok, B} = file:read_file(File),
    lists:foldl(fun(Line, Acc) ->
                        case parse_eop(Line) of
                            {ok, Mjd, V} -> Acc#{Mjd => V};
                            skip -> Acc
                        end
                end, #{}, binary:split(B, <<"\n">>, [global])).

parse_eop(Line) when byte_size(Line) >= 68 ->
    Field = fun(From, To) -> string:trim(binary_to_list(binary:part(Line, From - 1, To - From + 1))) end,
    try
        Mjd = round(list_to_float(Field(8, 15))),
        Xp = num(Field(19, 27)), Yp = num(Field(38, 46)), Ut = num(Field(59, 68)),
        {ok, Mjd, {Xp, Yp, Ut}}
    catch _:_ -> skip
    end;
parse_eop(_) -> skip.

num(S) -> case string:to_float(S) of {F, _} when is_float(F) -> F; _ -> float(list_to_integer(S)) end.

%% linear interpolation in the table at a (fractional) MJD
eop_at(Table, Mjd) ->
    D = floor(Mjd), F = Mjd - D,
    case {maps:find(D, Table), maps:find(D + 1, Table)} of
        {{ok, {X0, Y0, U0}}, {ok, {X1, Y1, U1}}} ->
            % a leap second between the two days: UT1 - UTC jumps by 1 s; interpolate UT1 - UTC without it
            U1c = case abs(U1 - U0) > 0.5 of true -> U1 - round(U1 - U0); false -> U1 end,
            {X0 + F * (X1 - X0), Y0 + F * (Y1 - Y0), U0 + F * (U1c - U0)};
        _ -> throw({frames, {no_eop, Mjd}})
    end.

%%% Coefficients (arcseconds unless stated), exactly as published, as {Numerator, Denominator} rationals

coefficients() ->
    #{gmst06 => gmst_poly(), obliquity06 => obliquity_poly(), zeta76 => zeta76(), z76 => z76(), theta76 => theta76(),
      zeta06 => zeta06(), z06 => z06(), theta06 => theta06(), delaunay => delaunay(),
      era => [{7790572732640, 10000000000000}, {100273781191135448, 100000000000000000}]}.

%% polynomial coefficients c_0 .. c_k as decimal strings, turned into exact rationals
dec(S) ->
    {Sign, Body} = case S of [$- | R] -> {-1, R}; _ -> {1, S} end,
    case string:split(Body, ".") of
        [I, F] -> {Sign * list_to_integer(I ++ F), pow10(length(F))};
        [I] -> {Sign * list_to_integer(I), 1}
    end.
pow10(0) -> 1;
pow10(K) -> 10 * pow10(K - 1).

gmst_poly() -> [dec(S) || S <- ["0.014506", "4612.156534", "1.3915817", "-0.00000044", "-0.000029956", "-0.0000000368"]].
obliquity_poly() -> [dec(S) || S <- ["84381.406", "-46.836769", "-0.0001831", "0.00200340", "-0.000000576", "-0.0000000434"]].
zeta76() -> [dec(S) || S <- ["0", "2306.2181", "0.30188", "0.017998"]].
z76() -> [dec(S) || S <- ["0", "2306.2181", "1.09468", "0.018203"]].
theta76() -> [dec(S) || S <- ["0", "2004.3109", "-0.42665", "-0.041833"]].
zeta06() -> [dec(S) || S <- ["2.650545", "2306.083227", "0.2988499", "0.01801828", "-0.000005971", "-0.0000003173"]].
z06() -> [dec(S) || S <- ["-2.650545", "2306.077181", "1.0927348", "0.01826837", "-0.000028596", "-0.0000002904"]].
theta06() -> [dec(S) || S <- ["0", "2004.191903", "-0.4294934", "-0.04182264", "-0.000007089", "-0.0000001274"]].
%% l, l', F, D, Om (IERS 2010, 5.43), arcseconds
delaunay() ->
    [[dec(S) || S <- L] || L <- [["485868.249036", "1717915923.2178", "31.8792", "0.051635", "-0.00024470"],
                                 ["1287104.79305", "129596581.0481", "-0.5532", "0.000136", "-0.00001149"],
                                 ["335779.526232", "1739527262.8478", "-12.7512", "-0.001037", "0.00000417"],
                                 ["1072260.70369", "1602961601.2090", "-6.3706", "0.006593", "-0.00003169"],
                                 ["450160.398036", "-6962890.5431", "7.4722", "0.007702", "-0.00005939"]]].
%% L_Me .. L_Ne (IERS 2010, 5.44), radians: {A, B} with A + B t
planetary() ->
    [{4.402608842, 2608.7903141574}, {3.176146697, 1021.3285546211}, {1.753470314, 628.3075849991},
     {6.203480913, 334.0612426700}, {0.599546497, 52.9690962641}, {0.874016757, 21.3299104960},
     {5.481293872, 7.4781598567}, {5.311886287, 3.8133035638}].

poly(Coefs, T) -> lists:foldr(fun({N, D}, Acc) -> N / D + T * Acc end, 0.0, Coefs).

frac(X) -> X - math:floor(X).
norm_angle(A) -> W = math:fmod(A, ?TURN), case W < 0 of true -> W + ?TURN; false -> W end.

%%% The tables, read once from priv/iers and kept in persistent_term

tables() ->
    case persistent_term:get({?MODULE, tables}, undefined) of
        undefined ->
            Dir = filename:join(code:priv_dir(pq), "iers"),
            {A0, A1} = read_series(filename:join(Dir, "tab5.3a.txt")),
            {B0, B1} = read_series(filename:join(Dir, "tab5.3b.txt")),
            {C0, C1} = read_series(filename:join(Dir, "tab5.2e.txt")),
            T = #{dpsi => {A0, A1}, deps => {B0, B1}, ee => {C0, C1}},
            persistent_term:put({?MODULE, tables}, T),
            T;
        T -> T
    end.

%% a series table: the rows after "j = 0" and after "j = 1": {S, C, [{Argument index, Multiplier}]}
read_series(File) ->
    {ok, B} = file:read_file(File),
    Lines = [string:trim(binary_to_list(L)) || L <- binary:split(B, <<"\n">>, [global])],
    {_, J0, J1} = lists:foldl(fun(L, {Blk, A0, A1}) ->
                                      case L of
                                          "j = 0" ++ _ -> {0, A0, A1};
                                          "j = 1" ++ _ -> {1, A0, A1};
                                          _ when Blk =:= none -> {Blk, A0, A1};
                                          _ ->
                                              case row(L) of
                                                  {ok, R} when Blk =:= 0 -> {Blk, [R | A0], A1};
                                                  {ok, R} -> {Blk, A0, [R | A1]};
                                                  skip -> {Blk, A0, A1}
                                              end
                                      end
                              end, {none, [], []}, Lines),
    {lists:reverse(J0), lists:reverse(J1)}.

row(L) ->
    case string:lexemes(L, " \t") of
        [_I, S, C | Ms] when length(Ms) =:= 14 ->
            try
                {ok, {num(S), num(C), [{I, list_to_integer(M)} || {I, M} <- lists:enumerate(Ms), M =/= "0"]}}
            catch _:_ -> skip
            end;
        _ -> skip
    end.
