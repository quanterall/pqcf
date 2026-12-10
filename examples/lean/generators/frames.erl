%% Writes examples/lean/certificates/frames.lean: the certificates of pq_frames (request from satellite-swarm-eagents,
%% phases G1-G3):
%%   - R1, R2, R3 are orthogonal with determinant 1 for any c, s with c^2 + s^2 = 1;
%%   - the precession matrix R3(-z) R2(theta) R3(-zeta) has the third row (sin theta cos zeta, -sin theta sin zeta,
%%     cos theta) (the pole of date in the reference frame);
%%   - the GMST polynomial and the ERA constants that pq_frames uses equal those printed in the IERS file
%%     priv/iers/tab5.2e.txt (read here from the file's text, not from pq_frames).
%% Run from the repository root (pq compiled), as geo.erl.
-module(frames).
-export([write/1]).

write(Dir) ->
    ok = file:write_file(filename:join(Dir, "frames.lean"), unicode:characters_to_binary(source())).

source() ->
    {ok, T} = file:read_file(filename:join([code:priv_dir(pq), "iers", "tab5.2e.txt"])),
    Text = binary_to_list(T),
    % "0.014506 + 4612.156534 t + 1.3915817 t^2 - 0.00000044 t^3 - 0.000029956 t^4 - 0.0000000368 t^5"
    {match, [Poly]} = re:run(Text, "\\n\\s*(0\\.014506[^\\n]*)", [{capture, all_but_first, list}]),
    Published = [lists:flatten(case Sign of "-" -> "-" ++ N; _ -> N end)
                 || [Sign, N] <- [[S, Nn] || [S, Nn] <- tokens(Poly)]],
    {match, [EraA, EraB]} = re:run(Text, "2\\*Pi\\*\\((0\\.\\d+) \\+ (1\\.\\d+)\\.T_u\\)", [{capture, all_but_first, list}]),
    #{gmst06 := Ours, era := [{A1, B1}, {A2, B2}]} = pq_frames:coefficients(),
    ["/-!\n# Rotations, the pole of date, and the sidereal-time constants (PQCF pq_frames, phases G1-G3 of the request\n",
     "from satellite-swarm-eagents; written by examples/lean/generators/frames.erl)\n-/\n\n",
     "namespace PqcfFrames\n\n",
     "open Matrix\n\n",
     "/-- R1, R2, R3 with c = cos a, s = sin a (active rotations of the axes, as in SOFA) -/\n",
     "def R1 (c s : ℚ) : Matrix (Fin 3) (Fin 3) ℚ := !![1, 0, 0; 0, c, s; 0, -s, c]\n",
     "def R2 (c s : ℚ) : Matrix (Fin 3) (Fin 3) ℚ := !![c, 0, -s; 0, 1, 0; s, 0, c]\n",
     "def R3 (c s : ℚ) : Matrix (Fin 3) (Fin 3) ℚ := !![c, s, 0; -s, c, 0; 0, 0, 1]\n\n",
     [["theorem ", R, "_orthogonal (c s : ℚ) (h : c ^ 2 + s ^ 2 = 1) : ", R, " c s * (", R, " c s)ᵀ = 1 := by\n",
       "  ext i j; fin_cases i <;> fin_cases j <;>\n",
       "    simp [", R, ", Matrix.mul_apply, Fin.sum_univ_three, Matrix.one_apply] <;>\n",
       "    first | linear_combination h | ring1\n\n",
       "theorem ", R, "_det (c s : ℚ) (h : c ^ 2 + s ^ 2 = 1) : (", R, " c s).det = 1 := by\n",
       "  simp [", R, ", Matrix.det_fin_three]; linear_combination h\n\n"] || R <- ["R1", "R2", "R3"]],
     "/-- the pole of date: the third row of R3(−z) R2(θ) R3(−ζ) (cos and sin of −a are c, −s) -/\n",
     "theorem precession_pole (cz sz ct st cze sze : ℚ) :\n",
     "    (R3 cz (-sz) * R2 ct st * R3 cze (-sze)) 2 = ![st * cze, -(st * sze), ct] := by\n",
     "  ext j; fin_cases j <;> simp [R2, R3, Matrix.mul_apply, Fin.sum_univ_three] <;> ring\n\n",
     "/-- the GMST polynomial (arcseconds) of pq_frames equals IERS 2010 table 5.2e, as printed there:\n  ",
     Poly, " -/\n",
     "theorem gmst06_coefficients : (", qlist(Ours), " : List ℚ) = [", lists:join(", ", [["(", P, " : ℚ)"] || P <- Published]), "] := by\n",
     "  norm_num\n\n",
     "/-- the Earth rotation angle's constants: 2π (", EraA, " + ", EraB, " T_u) in table 5.2e -/\n",
     "theorem era_coefficients : ((", integer_to_list(A1), " : ℚ) / ", integer_to_list(B1), ", (", integer_to_list(A2),
     " : ℚ) / ", integer_to_list(B2), ") = ((", EraA, " : ℚ), (", EraB, " : ℚ)) := by\n",
     "  norm_num\n\n",
     "end PqcfFrames\n"].

%% the signed numbers of "a + b t - c t^2 .."
tokens(Poly) ->
    {match, Ms} = re:run(" + " ++ Poly, "([+-])\\s*([0-9]+\\.[0-9]+)", [global, {capture, all_but_first, list}]),
    Ms.

qlist(L) -> ["[", lists:join(", ", [["(", integer_to_list(A), " : ℚ) / ", integer_to_list(B)] || {A, B} <- L]), "]"].
