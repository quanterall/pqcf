"""The thesis 1507.06762. It repeats the papers [1] to [30] of its list. extract.py takes every formula of these papers that the thesis prints with the same LaTeX (REPEATS).
Rules with a name "ID name" replace the formula `name` of the paper ID where the thesis prints it differently."""
PAPERS = ('hep-th/9909092 hep-th/9911210 hep-th/0103154 hep-th/0211181 hep-th/0307113 hep-th/0308087 hep-th/0309215 hep-th/0507149 hep-th/0511253 hep-th/0605157 hep-th/0612175 0704.3082 0706.1443 0711.1524 '
          '0806.1085 0807.0566 0810.2171 0810.2079 1005.2508 1105.3084 1106.5656 1106.3686 1107.2645 1108.3812 1212.3485 1304.2139 1404.7644 1406.0628 1412.6668 1502.00610').split()
REPEATS = {'1507.06762': PAPERS}
# names the thesis changes: regular expressions on the LaTeX without spacing and braces (extract.bare) of the paper -> the thesis
AB = [(r'(?<![a-z\\A-Z_])a(?=b|\\omega|\^2)', '\\epsilon'), (r'(?<=1-)a\^2', '\\epsilon^2')]
NOTATION = {'0704.3082': AB, '0706.1443': AB, '0807.0566': [(r'\\Delta\\varphi_1', '\\Delta\\varphi')], 'hep-th/0507149': [('T_2', 'T_p')],
            '0806.1085': [(r'2\\beta', '2i\\beta'), (r'(?<=omega_1\^2)\[F', '\\times[F')],                             # the phase of W_1 as exp(i omega_1 tau + 2i beta ...)
            'hep-th/0605157': [('v_0', 'u_0'), (r'\\Lambda_\+\^2\+\\Lambda_-\^2', '(\\Lambda_0^+)^2+(\\Lambda_0^-)^2'), ('K_A', 'K_A1^D'), ('K_B', 'K_B1^D')]}
SKIP = ('hep-th/0307113 p2z',)                                                                  # -cosh^2 rho, which the text has only in a metric
RULES = {'1507.06762': [('1005.2508 fd', '\\label{fd}', '\\right)+', '=\\Lambda'), ('1005.2508 fdr', '\\label{fd}', '=\\Lambda', '.\\eea'), ('1005.2508 A21', 'found from the equation for $\\delta$', 'A_{21}=', ',\\eea'),
    ('1107.2645 c3prf', '\\label{c3prf}', '\\mathcal{C}_j^{pr}=', '.\\eea', [('c_{\\Delta}^{pr}', '')])]}
