#!/usr/bin/env escript
%% Builds the reports: SERIES/ID.src or SERIES/ID/ID.src to .md, .tex and .pdf in the same folder, and catalog.json.
%%   rebar3 compile && RSE_EBIN=.../research_swarm_eagents/_build/default/lib/rse/ebin escript docs/reports/build.escript [ID ...]
%% Needs pdflatex and pdfinfo. The layout is the preprints' of the research swarm: its module rse_doc writes the three files from one description of the paper.
%% A source has "key: value" lines, an empty line, and then "# Section" headings, paragraphs, "- " bullets and tables:
%%   @born PAPER | PROCESS | CAPTION                                   recomputed now, from comparison/ee/born.config
%%   @hard NAME | UNIT | FACTOR | CAPTION                              data/hard_NAME.txt against data/published_hard.config
%%   @code                                                             then lines of commands, printed as they are
%%   @inline WIDTHS | CAPTION                                          then a line of heads and lines of cells
%%   @qed NAME | TEXT BEFORE THE PUBLISHED TABLE | CAPTION              data/qed_NAME.txt against the published rows in comparison/ee/README.md
%%   @md FILE | TEXT BEFORE THE TABLE | ROWS | COLUMNS | WIDTHS | CAPTION    a table of a README; rows "3-8", "1-50/4" (every fourth) or "*"
%% [@key] cites refs.config; the numbers follow the order of the citations.
main(Ids0) ->
    ok = io:setopts([{encoding, unicode}]),
    Dir = filename:dirname(filename:absname(escript:script_name())), put(dir, Dir), put(root, filename:join(Dir, "../..")),
    [code:add_patha(D) || D <- filelib:wildcard(filename:join(get(root), "_build/default/lib/*/ebin"))],
    [code:add_pathz(D) || D <- [os:getenv("RSE_EBIN", "")], D =/= ""],
    {module, _} = code:ensure_loaded(rse_doc), {module, _} = code:ensure_loaded(pq_ee_born),
    {ok, Refs} = file:consult(filename:join(Dir, "refs.config")),
    Srcs = lists:sort(lists:append([filelib:wildcard(filename:join(Dir, W)) || W <- ["*/*.src", "*/*/*.src"]])),
    Ids = case Ids0 of [] -> [filename:basename(F, ".src") || F <- Srcs]; _ -> Ids0 end,
    [one(F, maps:from_list(Refs)) || F <- Srcs, lists:member(filename:basename(F, ".src"), Ids)],
    catalog(Srcs).

one(F, Refs) ->
    {Meta, Body} = source(F), put(cites, []), put(code, []), put(refs, Refs),
    Abs = cite(maps:get("abstract", Meta)), Secs = sections(Body), Keys = lists:reverse(get(cites)),
    Doc = #{title => bin(maps:get("title", Meta)), authors => [<<"Quanterall">>], date => bin(maps:get("date", Meta)), note => note(),
            abstract => Abs, keywords => bin(maps:get("keywords", Meta)), sections => Secs,
            refs => [begin {T, U, L} = maps:get(K, Refs), #{n => I, text => bin(T), url => bin(U), label => bin(L), note => <<>>} end || {I, K} <- lists:enumerate(Keys)]},
    Base = filename:rootname(F), Fill = fun(T, A, Z) -> lists:foldl(fun({K, C}, X) -> [_, _] = binary:split(X, K), binary:replace(X, K, <<A/binary, C/binary, Z/binary>>) end, T, get(code)) end,
    Tex = Fill(binary:replace(rse_doc:tex(Doc), <<"\\usepackage{textcomp}">>, <<"\\usepackage{textcomp}\\makeatletter\\begingroup\\catcode39=13 \\gdef\\straight{\\catcode39=13 \\def'{\\textquotesingle}}\\endgroup\\g@addto@macro\\@noligs{\\straight}\\makeatother">>), <<"{\\footnotesize\\begin{verbatim}\n">>, <<"\n\\end{verbatim}}">>),
    nomatch =:= re:run(Tex, "\\[\\?\\]|non-Latin") orelse error({a_character_the_fonts_lack, F}),
    ok = file:write_file(Base ++ ".tex", Tex), ok = file:write_file(Base ++ ".md", Fill(unicode:characters_to_binary(rse_doc:md(Doc)), <<"```sh\n">>, <<"\n```">>)),
    ok = rse_doc:pdf(filename:dirname(F), filename:basename(Base)),
    {ok, Log} = file:read_file(Base ++ ".log"), {match, [Pages]} = re:run(Log, "Output written on .*?\\((\\d+) page", [dotall, {capture, [1], list}]),
    Bad = case re:run(Log, "^!.*|Overfull \\\\hbox \\((\\d{2,})[^\n]*|undefined.*", [multiline, global, {capture, first, list}]) of {match, M} -> M; nomatch -> [] end,
    ok = file:delete(Base ++ ".log"), io:format("~s: ~s pages ~p~n", [filename:basename(Base), Pages, Bad]).

note() -> <<"Preprint. Calculated with PQCF; the text was written by an AI system from the calculations and is not yet reviewed by a specialist">>.

source(F) ->
    {ok, B} = file:read_file(F), [H, Body] = binary:split(B, <<"\n\n">>),
    {maps:from_list([begin [K, V] = string:split(L, ": "), {unicode:characters_to_list(K), V} end || L <- string:split(H, "\n", all)]), Body}.

sections(Body) ->
    [begin [H | T] = string:split(S, "\n"), {bin(H), blocks(string:split(iolist_to_binary(T), "\n\n", all))} end
     || S <- tl(re:split(<<"\n", Body/binary>>, "\n# ", [{return, binary}]))].

blocks(Ps) -> join([block(string:trim(P)) || P <- Ps, string:trim(P) =/= <<>>]).
%% neighbouring paragraphs are one text; a paragraph's own line breaks are spaces, except before a bullet or a subheading
join([{text, A}, {text, B} | T]) -> join([{text, <<A/binary, "\n\n", B/binary>>} | T]);
join([H | T]) -> [H | join(T)];
join([]) -> [].

block(<<"@code\n", R/binary>>) ->
    N = integer_to_binary(length(get(code)) + 1), put(code, get(code) ++ [{<<"CODEBLOCK", N/binary, "END">>, R}]), {text, <<"CODEBLOCK", N/binary, "END">>};
block(<<"@inline ", R/binary>>) ->
    [H, Heads | Rows] = string:split(R, "\n", all), [Ws, Cap] = string:split(H, " | "), Cut = fun(L) -> string:split(L, " | ", all) end,
    {table, cite(Cap), lists:zip(Cut(Heads), [num(binary_to_list(W)) || W <- string:split(Ws, ",", all)]), [Cut(L) || L <- Rows]};
block(<<"@", R/binary>>) ->
    [Cmd, Rest] = string:split(string:replace(R, "\n", " ", all), " "), As = [string:trim(X) || X <- string:split(unicode:characters_to_binary(Rest), " | ", all)],
    table(unicode:characters_to_list(Cmd), As);
block(P) -> {text, cite(re:replace(P, "\n(?!- )", " ", [global, {return, binary}]))}.

table("born", [Paper, Proc, Cap]) ->
    {ok, Ts} = file:consult(filename:join(get(root), "comparison/ee/born.config")),
    [{_, _, Pr, Par, Cut, Unit, Pols, Rows}] = [T || T <- Ts, element(1, T) =:= binary_to_list(Paper), string:find(element(2, T), binary_to_list(Proc)) =/= nomatch],
    P0 = maps:without([gmu], Par), P = case Par of #{gmu := G} -> P0#{alpha => pq_ee_born:alpha_gmu(G, P0)}; _ -> P0 end,
    U = case Unit of 1 -> <<"pb">>; 1.0e-3 -> <<"fb">>; _ when Unit == 1000 -> <<"nb">> end,
    {table, cite(Cap), [{<<"√s, GeV"/utf8>>, 0.10}, {<<"P(1), P(2)">>, 0.14}, {<<"published, ", U/binary>>, 0.18}, {<<"PQCF, ", U/binary>>, 0.18}, {<<"difference / error">>, 0.16}],
     [[bin(integer_to_list(E)), pol(Pol), printed(W, Err), fix(V, places(Err) + 1), signed((V - W) / Err, 1)]
      || {E, Errs, Vs} <- Rows, {Pol, Err, W} <- lists:zip3(Pols, Errs, Vs), V <- [pq_ee_born:total(Pr, E, Pol, #{parameters => P, cos_max => Cut}) / Unit]]};
table("hard", [Name, Unit, Factor, Cap]) ->
    {ok, Pub} = file:consult(filename:join(get(dir), "sanc/data/published_hard.config")), {_, Heads, Rows} = lists:keyfind(binary_to_list(Name), 1, Pub),
    {ok, B} = file:read_file(filename:join([get(dir), "sanc/data", <<"hard_", Name/binary, ".txt">>])), K = binary_to_integer(Factor),
    Mine = maps:from_list([begin {ok, Pol, _} = erl_scan:string(Q ++ "."), {ok, Pt} = erl_parse:parse_term(Pol), {{list_to_integer(E), Pt}, {num(V) * K, num(D) * K}} end
                           || {match, L} <- [re:run(B, "\\S+ (\\d+) GeV (\\S+): (\\S+) \\+- (\\S+) pb", [global, {capture, all_but_first, list}])], [E, Q, V, D] <- L]),
    N = length(Heads),
    {table, cite(Cap), [{<<"√s, GeV"/utf8>>, 0.10}, {<<"P(1), P(2)">>, 0.14}] ++ [{<<(bin(H))/binary, ", ", Unit/binary>>, 0.44 / N} || H <- Heads] ++ [{<<"PQCF, ", Unit/binary>>, 0.18}],
     [[bin(integer_to_list(E)), pol(Pol)] ++ [bin(X) || X <- Xs] ++ [begin {V, D} = maps:get({E, Pol}, Mine), mc(V, D) end] || {E, Pol, Xs} <- Rows]};
table("qed", [Name, Before, Cap]) ->
    {ok, Md} = file:read_file(filename:join(get(root), "comparison/ee/README.md")), [_, After] = binary:split(Md, Before),
    {match, L} = re:run(After, "^\\|(.*, (\\d+) GeV) \\| SANC \\|(.*)\\|$", [multiline, global, unicode, {capture, all_but_first, binary}]),
    {ok, B} = file:read_file(filename:join([get(dir), "sanc/data", <<"qed_", Name/binary, ".txt">>])),
    {match, Q} = re:run(B, " (\\d+) GeV (\\S+): Born \\S+ pb, QED correction (\\S+) \\+- (\\S+) %", [global, {capture, all_but_first, list}]),
    Want = case Name of <<"gamma_z">> -> <<"γZ"/utf8>>; <<"z_z">> -> <<"ZZ">>; <<"gamma_gamma">> -> <<"γγ"/utf8>> end,
    Rows = lists:append([[[<<E/binary, " GeV">>, <<"SANC">> | [plain(string:trim(C)) || C <- string:split(Vs, "|", all)]],
                          [<<>>, bin([<<"PQCF, ±"/utf8>>, fix(lists:max([num(D) || [E1, _, _, D] <- Q, E1 =:= binary_to_list(E)]), 3)]) | [fix(num(V), 3) || [E1, _, V, _] <- Q, E1 =:= binary_to_list(E)]]]
                         || [T, E, Vs] <- L, string:find(T, Want) =/= nomatch]),
    Pols = [begin {ok, X, _} = erl_scan:string(P ++ "."), {ok, Pt} = erl_parse:parse_term(X), pol(Pt) end || ["250", P, _, _] <- Q], N = length(Pols),
    {table, cite(Cap), [{<<"√s"/utf8>>, 0.10}, {<<>>, 0.13}] ++ [{P, case N of 7 -> 0.076; _ -> 0.15 end} || P <- Pols], Rows};
table("md", [File, Before, Rows, Cols, Widths, Cap]) ->
    {ok, B} = file:read_file(filename:join(get(root), File)), [_, After] = binary:split(B, Before),
    {match, [T]} = re:run(After, "^ *\\|.*(\n *\\|.*)*", [multiline, {capture, first, binary}]),
    [Head, _ | Body] = [cells(L) || L <- string:split(T, "\n", all)],
    Is = case Cols of <<"*">> -> lists:seq(1, length(Head)); _ -> [binary_to_integer(X) || X <- string:lexemes(Cols, ",")] end,
    Rs = case Rows of <<"*">> -> Body; _ -> [A, Z | St] = [binary_to_integer(X) || X <- string:lexemes(Rows, "-/")], Step = case St of [] -> 1; [N0] -> N0 end,
                               [R || {J, R} <- lists:enumerate(Body), J >= A, J =< Z, (J - A) rem Step =:= 0] end,
    Pick = fun(R) -> [lists:nth(I, R) || I <- Is] end, Ws = [num(binary_to_list(W)) || W <- string:lexemes(Widths, ",")], true = length(Ws) =:= length(Is),
    {table, cite(Cap), lists:zip(Pick(Head), Ws), [Pick(R) || R <- Rs]}.

cells(L) -> L1 = re:replace(string:trim(L), "^\\||\\|$", "", [global, {return, binary}]), [plain(string:trim(C)) || C <- string:split(L1, "|", all)].
plain(C) -> lists:foldl(fun({A, Z}, X) -> re:replace(X, A, Z, [global, unicode, {return, binary}]) end, C, [{"\\[([^]]*)\\]\\([^)]*\\)", "\\1"}, {"`", ""}, {" -(?=\\d)", " \x{2212}"}, {"^-(?=\\d)", "\x{2212}"}]).

%% citations: [@a, @b] to [1, 2]
cite(T0) ->
    T = plain_code(bin(T0)),
    case re:run(T, "\\[(@[^]]+)\\]", [{capture, [0, 1], binary}]) of
        nomatch -> T;
        {match, [All, Ks]} ->
            Ns = [number(binary_to_list(string:trim(K, both, " @"))) || K <- string:split(Ks, ",", all)],
            cite(binary:replace(T, All, bin(["[", lists:join(", ", [integer_to_list(N) || N <- lists:sort(Ns)]), "]"])))
    end.
plain_code(T) -> binary:replace(T, <<"`">>, <<>>, [global]).
number(K) ->
    is_map_key(K, get(refs)) orelse error({no_reference, K}),
    case lists:member(K, get(cites)) of true -> ok; false -> put(cites, [K | get(cites)]) end,
    length(lists:dropwhile(fun(X) -> X =/= K end, get(cites))).

places(Err) -> max(0, -floor(math:log10(Err) + 1.0e-9)).
printed(W, Err) -> N = places(Err), bin([fix(W, N), "(", integer_to_list(round(Err * math:pow(10, N))), ")"]).
mc(V, D) -> N = max(0, places(D) + case round(D * math:pow(10, places(D))) of 1 -> 1; _ -> 0 end), bin([fix(V, N), "(", integer_to_list(round(D * math:pow(10, N))), ")"]).
fix(V, 0) -> minus(integer_to_list(round(V)));
fix(V, N) -> minus(io_lib:format("~.*f", [N, float(V)])).
signed(V, N) -> S = fix(V, N), case S of <<"−0.0"/utf8>> -> <<"0.0">>; _ -> S end.
pol({A, B}) -> bin([pn(A), ", ", pn(B)]).
pn(X) -> minus(io_lib:format("~p", [X])).
minus(X) -> binary:replace(bin(X), <<"-">>, <<"−"/utf8>>).
num(S) -> case string:to_float(S) of {error, _} -> case re:run(S, "^(-?\\d+)e(-?\\d+)$", [{capture, all_but_first, list}]) of {match, [M, X]} -> list_to_integer(M) * math:pow(10, list_to_integer(X)); _ -> float(list_to_integer(S)) end; {V, _} -> V end.
bin(X) -> unicode:characters_to_binary(X).

%% the catalogue, in the form the research swarm reads (OWN_CATALOG)
catalog(Srcs) ->
    Dir = get(dir),
    L = [begin
             {M, _} = source(F), Base = filename:rootname(F), G = fun(K) -> maps:get(K, M) end,
             {ok, Refs} = file:consult(filename:join(Dir, "refs.config")),
             {Cite, Url, _} = proplists:get_value(unicode:characters_to_list(G("source")), Refs), Rel = string:prefix(Base ++ ".pdf", Dir ++ "/"),
             {match, [Pages]} = re:run(os:cmd("pdfinfo '" ++ Base ++ ".pdf'"), "Pages: +(\\d+)", [{capture, all_but_first, list}]),
             [{id, bin(filename:basename(Base))}, {title, G("title")}, {authors, <<"Quanterall">>}, {date, G("date")}, {kind, <<"Reproduction">>},
              {source, [{cite, bin(Cite)}, {url, bin(Url)}]}, {file, bin(Rel)}, {pages, list_to_integer(Pages)},
              {abstract, re:replace(G("abstract"), " ?\\[@[^]]*\\]|`", "", [global, {return, binary}])}, {keywords, [string:trim(K) || K <- string:split(G("keywords"), ",", all)]}, {note, note()}]
         end || F <- Srcs, filelib:is_file(filename:rootname(F) ++ ".pdf")],
    ok = file:write_file(filename:join(Dir, "catalog.json"), json:format(L, fun enc/3)).
enc([{_, _} | _] = O, E, S) -> json:format_key_value_list(O, E, S);
enc(X, E, S) -> json:format_value(X, E, S).
