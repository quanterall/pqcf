%% Time scales (request from satellite-swarm-eagents, math inventory area 4b; phase M1): UTC, TAI, TT and UT1, with the
%% leap seconds of IERS Bulletin C (priv/iers/Leap_Second.dat), calendar dates and two-part Julian dates.
%%
%% TAI - UTC from the table (from 1972; earlier dates are refused: UTC then had rate offsets), TT = TAI + 32.184 s,
%% UT1 = UTC + (UT1 - UTC) (from the Earth orientation data, pq_frames:read_eop/1). Dates are two-part Julian dates
%% {2400000.5, MJD} as SOFA uses them; a UTC date inside a leap second (23:59:60) is written with its seconds
%% (utc_from_calendar/6 accepts 60). Every conversion has its inverse here, and the tests check that they compose to
%% the identity.
-module(pq_timescales).
-export([leap_seconds/0, tai_minus_utc/1, utc_from_calendar/6, utc_to_calendar/1, utc_to_tai/1, tai_to_utc/1,
         tai_to_tt/1, tt_to_tai/1, utc_to_tt/1, tt_to_utc/1, utc_to_ut1/2, ut1_to_utc/2, seconds_since_j2000_tt/1]).

-define(MJD0, 2400000.5).
-define(TT_TAI, 32.184).
-define(DAY, 86400.0).

%% [{Mjd, TaiMinusUtc}] in order
leap_seconds() ->
    case persistent_term:get({?MODULE, leaps}, undefined) of
        undefined ->
            {ok, B} = file:read_file(filename:join([code:priv_dir(pq), "iers", "Leap_Second.dat"])),
            L = [{round(list_to_float(Mjd)), list_to_integer(Dt)}
                 || Line <- string:split(binary_to_list(B), "\n", all),
                    [Mjd, _D, _M, _Y, Dt] <- [string:lexemes(Line, " \t")],
                    lists:prefix("4", Mjd) orelse lists:prefix("5", Mjd) orelse lists:prefix("6", Mjd)],
            persistent_term:put({?MODULE, leaps}, L),
            L;
        L -> L
    end.

%% TAI - UTC (seconds) on the UTC day MJD (integer or fractional)
tai_minus_utc(Mjd) ->
    case [Dt || {M, Dt} <- leap_seconds(), M =< Mjd] of
        [] -> throw({timescales, {before_1972, Mjd}});
        L -> lists:last(L)
    end.

%% a UTC calendar date and time (Sec may be 60 inside a leap second) -> {2400000.5, MJD + fraction}
utc_from_calendar(Y, Mo, D, H, Mi, S) ->
    Mjd = calendar:date_to_gregorian_days(Y, Mo, D) - calendar:date_to_gregorian_days(1858, 11, 17),
    % the day's length: 86401 s on a day that ends with a leap second
    Len = ?DAY + (tai_minus_utc(Mjd + 1) - tai_minus_utc(Mjd)),
    {?MJD0, Mjd + (H * 3600 + Mi * 60 + S) / Len}.

%% the inverse: {Y, Mo, D, H, Mi, S}
utc_to_calendar({D1, D2}) ->
    Mjdf = (D1 - ?MJD0) + D2,
    Mjd = floor(Mjdf),
    Len = ?DAY + (tai_minus_utc(Mjd + 1) - tai_minus_utc(Mjd)),
    Secs = (Mjdf - Mjd) * Len,
    {Y, Mo, D} = calendar:gregorian_days_to_date(Mjd + calendar:date_to_gregorian_days(1858, 11, 17)),
    H = min(23, floor(Secs / 3600)),
    Mi = min(59, floor((Secs - H * 3600) / 60)),
    {Y, Mo, D, H, Mi, Secs - H * 3600 - Mi * 60}.

%% UTC -> TAI: the seconds of the UTC day stretched by a leap second's day, plus TAI - UTC
utc_to_tai({D1, D2}) ->
    Mjdf = (D1 - ?MJD0) + D2,
    Mjd = floor(Mjdf),
    Len = ?DAY + (tai_minus_utc(Mjd + 1) - tai_minus_utc(Mjd)),
    Secs = (Mjdf - Mjd) * Len + tai_minus_utc(Mjd),
    {?MJD0, Mjd + Secs / ?DAY}.

%% TAI -> UTC: the inverse, by one correction (the offset of the UTC day the result falls in)
tai_to_utc({D1, D2}) ->
    Taif = (D1 - ?MJD0) + D2,
    Guess = Taif - tai_minus_utc(floor(Taif)) / ?DAY,
    Mjd = floor(Guess),
    Len = ?DAY + (tai_minus_utc(Mjd + 1) - tai_minus_utc(Mjd)),
    Secs = (Taif - Mjd) * ?DAY - tai_minus_utc(Mjd),
    % a TAI instant before this UTC day's start belongs to the day before (at a leap second's boundary)
    case Secs < 0 of
        true ->
            Mp = Mjd - 1,
            Lp = ?DAY + (tai_minus_utc(Mp + 1) - tai_minus_utc(Mp)),
            {?MJD0, Mp + ((Taif - Mp) * ?DAY - tai_minus_utc(Mp)) / Lp};
        false -> {?MJD0, Mjd + Secs / Len}
    end.

tai_to_tt({D1, D2}) -> {D1, D2 + ?TT_TAI / ?DAY}.
tt_to_tai({D1, D2}) -> {D1, D2 - ?TT_TAI / ?DAY}.
utc_to_tt(Utc) -> tai_to_tt(utc_to_tai(Utc)).
tt_to_utc(Tt) -> tai_to_utc(tt_to_tai(Tt)).

%% UT1 = UTC + Dut1 seconds (Dut1 = UT1 - UTC from the Earth orientation data)
utc_to_ut1({D1, D2}, Dut1) -> {D1, D2 + Dut1 / ?DAY}.
ut1_to_utc({D1, D2}, Dut1) -> {D1, D2 - Dut1 / ?DAY}.

%% seconds of TT since J2000 (2000-01-01T12:00:00 TT) for a UTC calendar time: what swarm_runs:epoch_after_j2000/1
%% approximates with UTC taken for TT (64.184 s off in 2026)
seconds_since_j2000_tt({Y, Mo, D, H, Mi, S}) ->
    {D1, D2} = utc_to_tt(utc_from_calendar(Y, Mo, D, H, Mi, S)),
    ((D1 - 2451545.0) + D2) * ?DAY.
