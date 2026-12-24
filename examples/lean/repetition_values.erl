%% The repetition-code sweep's exact values, and the identity behind them (pq_qec, pq_lean; decision record Q2).
%%
%% PQCF expands the enumeration over the failing error patterns into a polynomial in p, evaluates it exactly at the
%% physical error rates of the published sweep, and writes both out; Lean proves the enumeration and the binomial
%% closed form equal as polynomials, so the two columns of that sweep are one statement and not a comparison.
%%
%%   LEAN_CHECK_SRC=../erlang-lean4 DEMO=repetition_values sh examples/lean/run.sh
%%   ARGS=', "p.txt", "/tmp/repetition-exact.json"'   one rate per line, as written (decimals, not floats)
-module(repetition_values).
-export([main/1, main/3]).

-define(DISTANCES, [3, 5, 7, 9]).

main(Node) -> main(Node, "examples/lean/data/repetition_rates.txt", "/tmp/repetition-exact.json").

main(Node, RatesFile, Out) ->
    ok = io:setopts([{encoding, unicode}]),
    {ok, Bin} = file:read_file(RatesFile),
    Rates = [string:trim(L) || L <- binary:split(Bin, <<"\n">>, [global]), string:trim(L) =/= <<>>,
             binary:first(string:trim(L)) =/= $#],
    Rows = [row(D, Rates) || D <- ?DISTANCES],
    ok = file:write_file(Out, json(Rows, length(Rates))),
    io:format("~s: ~p distances at ~p rates, exactly~n~n", [Out, length(?DISTANCES), length(Rates)]),
    certify(Node).

row(D, Rates) ->
    {ok, Poly} = pq_symbolic:canonicalise(pq_qec:repetition_failure(D)),
    Values = [begin
                  {ok, V} = pq_symbolic:evaluate(Poly, #{p => rat(R)}, #{exact => true}),
                  {R, unrat(V)}
              end || R <- Rates],
    {D, unicode:characters_to_binary(pq_symbolic:pretty(Poly)), Values}.

%% a decimal as written, exactly: "0.00134438" is 134438/100000000
rat(R) -> {N, D} = pq_qec:decimal_rational(R), {rat, N, D}.

unrat({rat, N, D}) -> {N, D};
unrat(N) when is_integer(N) -> {N, 1}.

certify(none) -> ok;
certify(Node) ->
    Opts = #{checker => case Node of local -> local; _ -> {node, Node} end, timeout => 1800000},
    [begin
         {ok, #{source := S, verdict := V}} = pq_lean:repetition_failure(D, Opts),
         io:format("== d = ~p: ~p enumerated patterns against the binomial form, ~p bytes -> ~p (~p s)~n",
                   [D, length(element(2, pq_qec:repetition_failure(D))), byte_size(S), maps:get(status, V),
                    maps:get(elapsed_ms, V) div 1000])
     end || D <- ?DISTANCES].

%% the exact fraction, and a decimal long enough for the smallest value published (d = 9 at p = 0.001 is 1.26e-13)
value({N, D}) ->
    [<<"{\"fraction\": \"">>, integer_to_binary(N), $/, integer_to_binary(D),
     <<"\", \"decimal\": \"">>, pq_qec:decimal_string({N, D}, 30), <<"\"}">>].

json(Rows, N) ->
    [<<"{\n \"what\": \"the repetition code's logical failure probability, from PQCF's enumeration over the failing "
       "error patterns (pq_qec:repetition_failure/1), as a polynomial in p and evaluated exactly at the published "
       "sweep's rates\",\n \"rates\": ">>, integer_to_binary(N),
     <<",\n \"distances\": [\n">>,
     lists:join(<<",\n">>,
                [[<<"  {\"distance\": ">>, integer_to_binary(D), <<", \"polynomial\": \"">>, Poly,
                  <<"\",\n   \"exact\": {">>,
                  lists:join(<<",\n    ">>, [[$", R, <<"\": ">>, value(Val)] || {R, Val} <- Values]), <<"}}">>]
                 || {D, Poly, Values} <- Rows]),
     <<"\n ]\n}\n">>].
