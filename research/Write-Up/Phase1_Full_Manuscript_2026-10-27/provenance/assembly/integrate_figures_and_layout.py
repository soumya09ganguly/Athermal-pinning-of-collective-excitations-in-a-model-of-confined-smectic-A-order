from pathlib import Path

root=Path(__file__).resolve().parents[1]
methods=root/'fragments/numerical_methods.tex'
text=methods.read_text()
start=text.index(r'\begin{align}')
end=text.index(r'\end{align}',start)+len(r'\end{align}')
text=text[:start]+r'''\begin{equation}
H_{nm}=\left.\frac{\partial^2E}{\partial u_n\partial u_m}
\right|_{\boldsymbol u^\star},
\qquad H\boldsymbol e_\alpha=\Omega_\alpha^2\boldsymbol e_\alpha.
\label{eq:num_hessian}
\end{equation}
In reduced units the matrix acts as
\begin{align}
(H\boldsymbol\eta)_n&=d_n\eta_n-\eta_{n-1}-\eta_{n+1},\nonumber\\
d_n&=2+4\pi^2g\cos(2\pi u_n^\star).
\label{eq:num_stencil}
\end{align}'''+text[end:]
text=text.replace(r'calculations with LAPACK~\cite{Anderson1999}.',
                  r'calculations with SciPy/LAPACK~\cite{SciPy2020,Anderson1999}.')
text=text.replace('validated binary64 cuSOLVER GPU backend with one GPU owner.',
                  r'validated binary64 cuSOLVER GPU backend~\cite{cuSolver} with one GPU owner.')
text += r'''

\subsection{AI-assisted development and provenance}
\label{sec:num_AI}

Numerical protocols, C/Python implementations, analysis, and visualization
workflows were developed with assistance from OpenAI Codex. Available early
project-session records identify GPT-6.1 Sol (\texttt{gpt-6.1-sol}); the
model and reasoning setting of every later development session are not
documented. Trajectories and eigenpairs were computed by the explicit
solvers above. Analytic controls, saved-array recalculation, and independent
data-to-figure checks support verification of those outputs. The human
authors directed the physical questions and retain responsibility for the
interpretation and final article. The review package records the available
model provenance and its limits.
'''
methods.write_text(text)

results=root/'fragments/results.tex'
text=results.read_text()
start=text.index(r'\begin{center}')
end=text.index(r'\end{center}',start)+len(r'\end{center}')
text=text[:start]+r'''\begin{table}[b]
\caption{\label{tab:gaps}Direct zero-phase gap classification shared by the
four rational approximants. A frequency is reported only when its squared
value exceeds the empirical sensitivity scale.}
\begin{ruledtabular}
\begin{tabular}{ll}
$g$ & Reduced gap $\Delta$ or classification\\
\hline
$10^{-4}$ & unresolved\\
$10^{-3}$ & unresolved\\
$0.00133352$ & unresolved\\
$0.00177828$ & unresolved (positive raw curvature)\\
$0.00237137$ & $\simeq7.03\times10^{-6}$\\
$0.00316228$ & $\simeq5.63\times10^{-5}$\\
$10^{-2}$ & $\simeq1.80023\times10^{-2}$\\
\end{tabular}
\end{ruledtabular}
\end{table}'''+text[end:]
text=text.replace('approximants:\n'+r'\begin{table}',
                  'approximants (Table~'+r'\ref{tab:gaps}'+').\n'+r'\begin{table}')
text=text.replace(r'$V=0.003,0.0015,0.00075,0.000375$, the measured angular frequencies are',
                  r'$V=0.003$, $0.0015$, $0.00075$, and $0.000375$, the measured angular frequencies are')
text=text.replace(r'$0.01651438,0.01765963,0.01791816,0.01798136$.',
                  r'$0.01651438$, $0.01765963$, $0.01791816$, and $0.01798136$.')

def figure(name,label,caption):
    return '\n'+r'\begin{figure*}[t]'+'\n'+r'\centering'+'\n'+(
        r'\includegraphics[width=\textwidth]{'+name+'.pdf}\n')+(
        r'\caption{\label{'+label+'}'+caption+r' \AIfigure}'+'\n')+r'\end{figure*}'+'\n\n'

fig2=figure('fig02_structure','fig:structure',r'''Structural organization at
$N=643$, $j=5$ ($L=648$), comparing $g=10^{-4}$ and $10^{-2}$.
(a) Topological bond density versus particle label, with total weight $j$.
(b) Center structure factor, with $G_{\rm sol}=2\pi j/L$.
(c) Physical particle intensity near the substrate carrier $G=2\pi$.
Both $S_{\rm sol}/j$ and $S_x/N$ are normalized intensities. Physical
wavevectors are $Q=2\pi k/L$; they differ from the bond field's label-space
FFT axis. Panel (c) displays direct intensities above $10^{-10}$; complete
data and corrected-FFT comparisons accompany the figure. Spatial order
alone does not establish sliding.''')
fig3=figure('fig03_spectrum','fig:spectrum',r'''Collective restoring
spectrum. (a) Direct zero-phase gaps for the four coprime approximants at
seven couplings. Open downward triangles mark $\sqrt{\epsilon_\lambda}$,
an empirical numerical resolution scale; they do not represent exact zero
gaps or rigorous upper confidence bounds. Signed raw eigenvalues remain
in the data. (b) Resolved finite-$q$ dispersion at $g=10^{-4}$, using
$q=\theta/(N+j)$ and $0<\theta\leq1$. Lines show the $cq$ contribution
with saved fitted slopes $c=0.28262$--$0.28294$. The free fitted intercept
does not replace the direct zero-phase result. The comparison tests
approximant robustness, without fitting critical exponents.''')
fig4=figure('fig04_modes','fig:modes',r'''Identification of the translation
band at $N=643$, $j=5$, and $\theta=0$. (a,b) Unit-norm translation proxy,
its projection onto the lowest five modes, and a phase-aligned lowest
eigenvector. (c) Whole-band and single-mode overlap; the band retains
$0.99999984$ and $0.99831568$ of the proxy weight at weak and strong
coupling. Individual vectors can rotate within a nearly degenerate band.
(d) Lowest five frequencies. The unresolved weak-coupling lowest mode is
shown at its resolution scale by an open triangle. The proxy is an
approximate geometric direction, rather than an exact symmetry tangent.''')
fig5=figure('fig05_motion','fig:motion',r'''Recorded conservative motion
and harmonic validation at $N=643$, $j=5$. Matched initial mean core speed
$V=0.003$ is used, rather than matched excitation energy.
(a) Weak-coupling cores advance about $12$ substrate periods.
(b) Strong-coupling cores undergo bounded oscillations. Thin traces are
individual cores; thick curves show their mean. The two ordinates differ.
(c) Weak-coupling topological density near one core; the white line is its
tracked half-level position. Height/color represents density, not
transverse displacement. (d) Smaller kicks approach the Hessian frequency.
Extrapolating the three smallest kicks versus $V^2$ gives $0.01800338$,
within $0.0061\%$ of $0.01800229$. This is an amplitude check in one cell.
Finite-kick transport is not a measurement of a static depinning threshold.''')
text=text.replace(r'\subsection{A soft branch and coupling-dependent pinning}',
                  fig2+r'\subsection{A soft branch and coupling-dependent pinning}')
text=text.replace('The mode projection supplies the physical identification',
                  fig3+'The mode projection supplies the physical identification')
text=text.replace(r'\subsection{Actual collective motion and the harmonic limit}',
                  fig4+r'\subsection{Actual collective motion and the harmonic limit}')
text+=fig5
results.write_text(text)
