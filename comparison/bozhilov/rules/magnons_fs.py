E='\\eea'
V=('\\tilde{v}','\\vt ')
D=('\\tilde{\\kappa}','\\kt ')
A='explicit solutions for the coefficients'
Z=[('z^2_-','\\zmm '),('z^2_+','\\zpp '),('z_+','\\zp ')]
RULES={
'1005.2508':[
 ('c2','\\label{HNR}','-\\chi^3+','\\chi^2'),
 ('c1','-\\chi^3+','&&-\\left.','\\chi-'),
 ('c0','\\chi^2\\right.','\\chi-','\\right\\}'),
 ('E','renam' ,'\\mathcal{E}=',',\n',[V,D]),
 ('J1','renam','\\mathcal{J}_1=',',\n\\\\',[V,D]),
 ('J2','renam','\\mathcal{J}_2=',',\n\\\\',[V,D,('\\chi_n)\\right)','\\chi_n\\right)')]),
 ('p','renam','&&p=',',\n\\\\',[V,D]),
 ('delta','renam','&&\\delta=',', \\\\',[V,D]),
 ('p0','\\label{ctpj2}','p=\\arcsin',','),('J20','\\label{ctpj2}','\\mathcal{J}_2=',',\\eea'),
 ('v_0','\\label{zms}','v_0=',',\\h'),('nu_0','\\label{zms}','\\nu_0=','.\\eea'),
 ('eps','the equation for $\\mathcal{J}_1$ gives','\\epsilon=','.\\eea'),
 ('fd','\\label{fd}','\\right)+','=\\Lambda'),
 ('disp','\\label{IEJ1}','=','.\\eea'),
 ('v_1',A,'&&v_1=',',\n\\eea'),('v_2',A,'&&v_2=',',\n\\eea'),('vt_1',A,'\\tilde{v}_1=',',\n\\eea'),
 ('vt_1c',A,'\\tilde{v}_1=',',\n\\eea',[('\\sin^2(p)+\\sin(2p)','\\sin^3(p)+\\sin(2p)')]),
 ('vt_2',A,'\\tilde{v}_2=',',\\eea',[('+-5','-5')]),('omega_1',A,'\\omega_1=',',\n\\eea'),
 ('nu_1',A,'\\nu_1=',',\n\\eea'),('nu_2',A,'\\nu_2=',', \\eea'),
 ('A_21',A,'A_{21}=',',\\\\'),('chi_n1',A,'\\chi_{n1}=','.\\eea')],
'1106.3686':[
 ('f1p','\\label{fjs}','f\'_1=',',\n\\\\'),('f2p','\\label{fjs}','f\'_2=','\n,\\eea'),
 ('psi2','\\label{00r}','&&\\psi\'^2=',',\n\\\\'),
 ('s1','(\\chi_{p}-\\chi)(\\chi-\\chi_{m})(\\chi-\\chi_{n}) ,','&&\\chi_p+\\chi_m+\\chi_n=',',\\\\'),
 ('s2','\\label{3eqs}','\\chi_n=',',\\\\'),('s3','\\label{3eqs}','\\chi_n=-',',\\eea'),
 ('E','\\label{E}','}{TR^2}\n=',',\n\\\\'),('J1','\\label{J1}','{TR^2}=',',\n\\\\'),('J2','\\label{J2}','{TR^2}=',',\\eea'),
 ('p1','\\label{p1}','&&p_1=',',\\eea'),('p2','\\label{p2}','&&p_2=',',\\eea'),
 ('chi_p0','\\label{chi}','\\chi_{p0}=',', \\\\'),('chi_p1','\\label{chi}','\\chi_{p1}=',',\\eea'),('chi_p2','\\label{chi}','\\chi_{p2}=','\\\\'),
 ('chi_m1','\\label{chi}','\\chi_{m1}=',', \\\\'),('chi_n1','\\label{chi}','\\chi_{n1}=',',\n\\\\'),('W_1','\\label{chi}','W_1=','.\\eea'),
 ('J10','\\label{j2ex}','\\mathcal{J}_1=',',\\eea'),
 ('v_0','\\label{zms}','v_0=',',\\h'),('u_0','\\label{zms}','u_0=',', \\h'),
 ('echr1','\\label{echr1}','=','.\\eea'),('eps','\\label{eps}','\\epsilon=','.\\eea'),
 ('IEJ1','\\label{IEJ1}','=','.\\eea'),('K_1','\\label{kn1f}','K_1=','\n='),('K_1b','\\label{kn1f}','\\sin(\\Phi)\n=','\n.\\eea'),
 ('Phi','\\label{Phi}','\\Phi=','\n,\\eea'),('IEJ1f','\\label{IEJ1f}','=','.\\eea'),('IEJ10','\\label{IEJ10}','\\mathcal{J}_2 =','.\\eea')],
'0810.2079':[
 ('zp','z^2_\\pm','=',', \\\\',[('\\pm','+')]),('zm','z^2_\\pm','=',', \\\\',[('\\pm','-')]),
 ('E','conserved string energy $E_s$ and the angular momenta','\\mathcal{E} =',', \\\\',[Z[0],Z[1],Z[2]]),
 ('J1','\\label{cqsGM}','\\mathcal{J}_1=',', \\\\',Z),('J2','\\label{cqsGM}','\\mathcal{J}_2=',',\\h',Z),
 ('p','\\label{pws}','&-&','.\\eea',Z),
 ('disp','Expanding the elliptic integrals','E-J_1&=&','.\n\\eea',[('J_1','\\Ja'),('J_2','\\Jb')]),
 ('disp1','taking $J_2\\to 0$','E-J_1=','.\n\\eea',[('J_1','\\Ja')])],
'1711.09252':[
 ('Lr','\\label{Lr}','L=',',\\eea',[("\\theta'^2",'\\thp^2'),("(1+v)f'",'(1+v)\\fp '),("(1-v)f'",'(1-v)\\fp ')]),('fif','\\label{fif}','f\'(\\xi)=',',\n\\eea'),('r00','\\label{00r}','\\theta\'^2=',',\\eea'),
 ('C','\\label{01r}','\\omega=','.\\eea'),('rr','\\label{00rr}','\\theta\'^2 =','.\\eea'),
 ('chi2','\\label{ecp}','\\chi\'^2 =',',\\eea'),
 ('ad','\\label{ad}','d\\xi=','\\quad\n\\to'),
 ('Es','\\label{Es}','E_s&=&',',\\\\'),('M','\\label{S}','M&=&',',\\\\'),('J1','\\label{Jp}','J_1&=&',',\\\\'),('J','\\label{Jf}','J&=&','.\\eea'),
 ('df','\\label{df}','\\Delta\\phi=','.\\eea'),
 ('ecr1','given in (\\ref{ecrf}) can be expressed by','=\n\\\\','.\\eea'),('ecr2','\\label{ecr2}','\\approx','.\\eea'),
 ('v_1','\\label{v}','v_1=',',\\h'),('v_2','\\label{v}','v_2=',',\\\\'),('W_1','\\label{v}','W_1=',',\\h'),
 ('finiteE','\\label{finiteE}','=','.\n\\eea',[('+{\\cal O}(\\epsilon^2)','')]),('e','\\label{e}','\\epsilon=','.\\eea'),
 ('finiteEf','\\label{finiteEf}','=',',\n\\eea')],
}
