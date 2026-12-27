#!/usr/bin/env escript
%% cbar c -> g gamma g with polarised quarks at 24, 91 and 500 GeV, https://arxiv.org/abs/2506.09700. Ten seconds with Rust.
%%   rebar3 compile && escript comparison/sanc/prompt.escript [Millions of points]
main(Args) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, M, B} = compile:file(filename:join(filename:dirname(escript:script_name()), "sanc"), [binary]), {module, M} = code:load_binary(M, "", B),
    N = case Args of [K | _] -> sanc:num(K); _ -> 1 end, O = #{points => round(N * 1000000)},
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
