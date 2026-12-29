#!/usr/bin/env escript
%% cbar c -> g gamma g with polarised quarks at 24, 91 and 500 GeV, https://arxiv.org/abs/2506.09700. Ten seconds with Rust.
%%   rebar3 compile && escript comparison/sanc/prompt.escript [Millions of points [Seed]]
%% Seed: another start of the random numbers, default 1; use 1001, 2001, ..., because neighbouring numbers share starts
main(Args) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, M, B} = compile:file(filename:join(filename:dirname(escript:script_name()), "sanc"), [binary]), {module, M} = code:load_binary(M, "", B),
    {N, Seed} = case Args of [K, S | _] -> {sanc:num(K), list_to_integer(S)}; [K] -> {sanc:num(K), 1}; _ -> {1, 1} end, O = #{points => round(N * 1000000), seed => Seed},
    % the paper has the antiquark first
    [begin
         #{'--' := {A, Da}, '-+' := {C, Dc}, '+-' := {E, De}, '++' := {F, Df}} = pq_qq_prompt:helicity_totals(Rs, O), {T, Dt} = pq_qq_prompt:total(Rs, {0, 0}, O),
         sanc:table(io_lib:format("~b GeV, pb", [Rs]), ["", "0, 0", "+ +", "− −", "+ −", "− +"],
                    [[Name | V] || {Name, V} <- lists:zip(["ReneSANCe", "CalcHEP", "WHIZARD"], Pub)]
                    ++ [["PQCF" | [sanc:e(X, D, if X < 1 -> 6; true -> 2 end) || {X, D} <- [{T, Dt}, {F, Df}, {A, Da}, {C, Dc}, {E, De}]]]])
     end || {Rs, Pub} <- [
        {24, [["10600(100)", "1670(10)", "1670(10)", "19700(100)", "19700(100)"], ["10600(100)", "1670(10)", "1670(10)", "19700(100)", "19700(100)"],
                 ["10600(100)", "1660(10)", "1660(10)", "19600(100)", "19600(100)"]]},
        {91, [["1330(10)", "15.22(1)", "15.22(1)", "2650(10)", "2650(10)"], ["1330(10)", "15.21(1)", "15.21(1)", "2660(10)", "2660(10)"],
                 ["1330(10)", "15.21(1)", "15.21(1)", "2640(10)", "2640(10)"]]},
        {500, [["69.8(1)", "0.0259(1)", "0.0259(1)", "139(1)", "139(1)"], ["69.7(1)", "0.0259(1)", "0.0259(1)", "139(1)", "139(1)"],
                  ["69.7(2)", "0.0259(1)", "0.0259(2)", "139(1)", "139(1)"]]}]].
