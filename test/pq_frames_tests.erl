%% pq_frames (request from satellite-swarm-eagents, phases G1-G3): against the IAU SOFA library's published test values
%% (t_sofa_c.c, release 2023-10-11: iauEra00, iauGmst06, iauGst06a, iauNut06a), and the rotations' properties.
-module(pq_frames_tests).
-include_lib("eunit/include/eunit.hrl").

close(A, B, Tol) -> abs(A - B) =< Tol.

sofa_test_() ->
    {timeout, 120, fun() ->
        ?assert(close(pq_frames:era(2400000.5, 54388.0), 0.4022837240028158102, 1.0e-12)),
        ?assert(close(pq_frames:gmst06(2400000.5, 53736.0, 2400000.5, 53736.0), 1.754174971870091203, 1.0e-12)),
        ?assert(close(pq_frames:gst06(2400000.5, 53736.0, 2400000.5, 53736.0), 1.754166137675019159, 1.0e-11)),
        {Dpsi, Deps} = pq_frames:nut06a(pq_frames:centuries(2400000.5, 53736.0)),
        % the IERS tables against SOFA's own series: agreement to about 0.1 microarcsecond
        ?assert(close(Dpsi, -0.9630912025820308797e-5, 1.0e-12)),
        ?assert(close(Deps, 0.4063238496887249798e-4, 1.0e-12))
    end}.

orthogonal(M) ->
    Mt = pq_frames:transpose(M), I = pq_frames:mmul(M, Mt),
    lists:all(fun({R, C}) -> close(element(C, element(R, I)), case R of C -> 1.0; _ -> 0.0 end, 1.0e-14) end,
              [{R, C} || R <- [1, 2, 3], C <- [1, 2, 3]]).

det({{A, B, C}, {D, E, F}, {G, H, I}}) -> A * (E * I - F * H) - B * (D * I - F * G) + C * (D * H - E * G).

rotations_test_() ->
    {timeout, 120, fun() ->
        T = 0.26,
        Ms = [pq_frames:r1(0.3), pq_frames:r2(-1.1), pq_frames:r3(2.5), pq_frames:prec76(T), pq_frames:prec06(T),
              pq_frames:bias06(), pq_frames:gcrs_to_itrs({2460000.5, 0.25}, {2460000.5, 0.2508}, 1.0e-6, 2.0e-6, #{})],
        [?assert(orthogonal(M)) || M <- Ms],
        [?assert(close(det(M), 1.0, 1.0e-14)) || M <- Ms],
        % IAU 1976 and 2006 precession agree to a few tens of milliarcseconds over 26 years
        D = pq_frames:mmul(pq_frames:prec76(T), pq_frames:transpose(pq_frames:prec06(T))),
        ?assert(abs(element(2, element(1, D))) < 1.0e-6)
    end}.

eop_test() ->
    Dir = filename:dirname(code:which(?MODULE)),
    [F | _] = [F || F <- [filename:join([Dir, "..", "test", "fixtures", "finals_excerpt.txt"]),
                           filename:join([Dir, "..", "..", "..", "..", "test", "fixtures", "finals_excerpt.txt"]),
                           "test/fixtures/finals_excerpt.txt"], filelib:is_regular(F)],
    E = pq_frames:read_eop(F),
    ?assertEqual(11, map_size(E)),
    {X, Y, U} = pq_frames:eop_at(E, 59683.5),
    ?assert(close(X, (0.056532 + 0.057880) / 2, 1.0e-12)),
    ?assert(close(Y, (0.452863 + 0.454480) / 2, 1.0e-12)),
    ?assert(close(U, (-0.0965616 - 0.0969019) / 2, 1.0e-12)).
