%% Gravity field models in the ICGEM format (request from satellite-swarm-eagents; phase G1): the .gfc files of the
%% International Centre for Global Earth Models (http://icgem.gfz-potsdam.de; format: F. Barthelmes, W. Köhler, ICGEM
%% format, GFZ, versions icgem1.0 and icgem2.0), static and time-variable, into pq_geopotential's model.
%%
%%   read(File) -> {ok, Parsed} | {error, Why}
%%   model(Parsed, Time, Opts) -> pq_geopotential model at Time (a decimal year, e.g. 2026.94), N = max_degree or
%%                                Opts n => N (truncation)
%%
%% Lines after end_of_head:
%%   gfc  n m C S [sigma_C sigma_S]                         static
%%   gfct n m C S sC sS t0 [t1]                             reference value at t0 (icgem1.0: t0 only; 2.0: valid t0..t1)
%%   trnd n m C S sC sS [t0 t1]                             trend per year
%%   acos n m C S sC sS [t0 t1] period                      annual / semi-annual amplitude of cos(2 pi (t - t0)/P)
%%   asin n m C S sC sS [t0 t1] period                      ... of sin
%% Times are yyyymmdd[.dddd] (as in the files); periods in years. Exponents may be written with D (Fortran).
-module(pq_icgem).
-export([read/1, parse/1, model/3, decimal_year/1]).

read(File) ->
    case file:read_file(File) of
        {ok, B} -> parse(B);
        Error -> Error
    end.

parse(Bin) ->
    Lines = [string:trim(binary_to_list(L)) || L <- binary:split(Bin, <<"\n">>, [global])],
    {Head, Body} = lists:splitwith(fun(L) -> not lists:prefix("end_of_head", L) end, Lines),
    case Body of
        [] -> {error, no_end_of_head};
        [_ | Data] ->
            H = maps:from_list([{list_to_atom(K), V} || L <- Head, [K, V | _] <- [string:lexemes(L, " \t")]]),
            Need = [earth_gravity_constant, radius, max_degree],
            case [K || K <- Need, not maps:is_key(K, H)] of
                [] ->
                    Format = maps:get(format, H, "icgem1.0"),
                    Terms = lists:foldl(fun(L, Acc) -> term(L, Format, Acc) end, #{}, Data),
                    {ok, #{gm => num(maps:get(earth_gravity_constant, H)), r => num(maps:get(radius, H)),
                           n => list_to_integer(maps:get(max_degree, H)), name => maps:get(modelname, H, ""),
                           norm => maps:get(norm, H, "fully_normalized"), tide_system => maps:get(tide_system, H, ""),
                           format => Format, terms => Terms}};
                Missing -> {error, {missing_header, Missing}}
            end
    end.

%% #{{N, M} => [{Kind, C, S, T0, Period}]}
term(L, Format, Acc) ->
    case string:lexemes(L, " \t") of
        [K | Rest] when K =:= "gfc"; K =:= "gfct"; K =:= "trnd"; K =:= "acos"; K =:= "asin" ->
            [N, M, C, S | More] = Rest,
            Key = {list_to_integer(N), list_to_integer(M)},
            Kind = list_to_atom(K),
            {T0, Period} = times(Kind, More, Format),
            Acc#{Key => [{Kind, num(C), num(S), T0, Period} | maps:get(Key, Acc, [])]};
        _ -> Acc
    end.

%% the reference epoch and period of a line (after the two sigmas)
times(gfc, _, _) -> {undefined, undefined};
times(_Kind, [_, _ | Rest], "icgem2.0") ->
    case Rest of
        [T0, _T1, P] -> {decimal_year(T0), num(P)};
        [T0, _T1] -> {decimal_year(T0), undefined};
        [T0] -> {decimal_year(T0), undefined};
        [] -> {undefined, undefined}
    end;
times(gfct, [_, _, T0 | _], _) -> {decimal_year(T0), undefined};
times(Kind, [_, _, P | _], _) when Kind =:= acos; Kind =:= asin -> {undefined, num(P)};
times(_, _, _) -> {undefined, undefined}.

%% the model at Time (a decimal year): C(t) = gfc + gfct + trnd (t - t0) + acos cos(2 pi (t - t0)/P) + asin sin(..),
%% t0 the epoch of the term's gfct line (icgem1.0) or its own (icgem2.0)
model(#{gm := GM, r := R, n := N0, terms := Terms}, Time, Opts) ->
    N = min(N0, maps:get(n, Opts, N0)),
    Eval = fun(Lines) ->
                   Ref = case [T || {gfct, _, _, T, _} <- Lines] of [T | _] -> T; [] -> undefined end,
                   lists:foldl(fun({Kind, C, S, T0a, P}, {Ca, Sa}) ->
                                       T0 = case T0a of undefined -> Ref; _ -> T0a end,
                                       Dt = case T0 of undefined -> 0.0; _ -> Time - T0 end,
                                       F = case Kind of
                                               gfc -> 1.0; gfct -> 1.0; trnd -> Dt;
                                               acos -> math:cos(2 * math:pi() * Dt / P);
                                               asin -> math:sin(2 * math:pi() * Dt / P)
                                           end,
                                       {Ca + F * C, Sa + F * S}
                               end, {0.0, 0.0}, Lines)
           end,
    Vals = maps:map(fun(_, Lines) -> Eval(Lines) end, maps:filter(fun({Nn, _}, _) -> Nn =< N end, Terms)),
    #{gm => GM, r => R, n => N,
      c => maps:map(fun(_, {C, _}) -> C end, Vals),
      s => maps:map(fun(_, {_, S}) -> S end, Vals)}.

%% yyyymmdd[.dddd] -> a decimal year
decimal_year(S) ->
    V = num(S),
    Date = trunc(V), Frac = V - Date,
    Y = Date div 10000, Mo = (Date div 100) rem 100, D = Date rem 100,
    Doy = calendar:date_to_gregorian_days(Y, Mo, D) - calendar:date_to_gregorian_days(Y, 1, 1),
    Days = case calendar:is_leap_year(Y) of true -> 366; false -> 365 end,
    Y + (Doy + Frac) / Days.

num(S) ->
    T = [case C of $D -> $E; $d -> $e; _ -> C end || C <- S],
    case string:to_float(T) of
        {F, _} when is_float(F) -> F;
        _ ->
            case string:to_integer(T) of
                {I, _} when is_integer(I) -> float(I);
                _ ->
                    % "1e-9" style without a decimal point
                    case string:split(T, "e") of
                        [Mant, Exp] -> list_to_integer(Mant) * math:pow(10, list_to_integer(Exp));
                        _ -> throw({icgem, {bad_number, S}})
                    end
            end
    end.
