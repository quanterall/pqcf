-module(pq_app).
-behaviour(application).
-export([start/2, stop/1]).

start(_Type, _Args) ->
    case nif_status() of
        ok ->
            pq_sup:start_link();
        unavailable ->
            logger:warning("pq: starting without the Rust NIF; pq_nif's functions raise nif_not_loaded, the "
                           "pure-Erlang modules are unaffected"),
            pq_sup:start_link();
        {error, _} = Error ->
            Error
    end.

%% The NIF is optional, as native/build.sh says and pq_nif's on_load allows: without cargo the library is skipped,
%% the module still loads, and only pq_nif's own functions raise. check_version/0 is one of them, so calling it
%% without the library raised nif_not_loaded here and the application would not start at all.
nif_status() ->
    try pq_nif:check_version()
    catch error:nif_not_loaded -> unavailable
    end.

stop(_State) ->
    ok.
