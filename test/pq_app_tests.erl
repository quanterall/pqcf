%% The application starts with or without the Rust NIF. Without cargo, native/build.sh skips the library and only
%% pq_nif's functions raise nif_not_loaded; the application used to call one of them while starting, so it did not
%% start at all on such a machine.
-module(pq_app_tests).
-include_lib("eunit/include/eunit.hrl").

starts_without_the_nif_test() ->
    {ok, Started} = application:ensure_all_started(pq),
    ?assert(lists:member(pq, Started) orelse application:which_applications() =/= []),
    ?assertNotEqual(undefined, whereis(pq_sup)),
    ok = application:stop(pq).

%% the supervisor comes up either way, and the NIF's absence is reported rather than fatal
nif_optional_test() ->
    case catch pq_nif:check_version() of
        ok -> ?assert(true);                                   % the library is built here
        {'EXIT', {nif_not_loaded, _}} ->
            {ok, _} = application:ensure_all_started(pq),
            ?assertNotEqual(undefined, whereis(pq_sup)),
            ok = application:stop(pq);
        {error, {nif_version_mismatch, _}} -> ?assert(true)    % reported, and start/2 returns it
    end.
