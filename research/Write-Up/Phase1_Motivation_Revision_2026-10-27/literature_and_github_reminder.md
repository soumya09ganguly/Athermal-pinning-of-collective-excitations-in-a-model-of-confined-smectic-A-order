# Smectic-A manuscript: literature bridge and deferred repository task

Working research note. The manuscript and simulation data have not been changed.

## User's clarified motivation

The system of interest is a smart material with Smectic-A-like layering and adjustable matrix-mediated pinning. Aerogel motivated the confining medium. The periodic substrate is a deliberate idealization chosen to isolate elastic accommodation and registration locking. The paper must explain this assumption explicitly. Critical-window finite-size scaling belongs to a separate research project.

## Scientific distinction to preserve

A smectic density wave has a periodic dependence on layer displacement. Random matrix coupling can therefore produce local pinning terms periodic in that displacement, even though their reference phases and strengths vary randomly in physical space. Replacing these by the same cosine at every site assumes coherent registry and uniform strength; it is not a controlled disorder average of aerogel.

For illustration, take rho(z) = rho_0 + rho_1 cos[q_0 z - phi(z)] and an imposed coherent component V_ext(z) = -V_p cos(Qz). Retaining the slowly varying product gives F_lock approximately -(V_p rho_1/2) integral dz cos[(q_0-Q)z-phi(z)]. This is a model derivation. A phase-only reduction also assumes the smectic amplitude remains established. A full derivation must distinguish the layer-density phase from the collective phase of the discommensuration array.

Periodic micropillar experiments provide a materials precedent for engineered SmA defect landscapes. Their micrometre-scale focal-conic textures are not direct realizations of the molecular-layer FK registry coordinate. A coherent external field near the molecular layering wavevector requires its own physical justification.

## Primary references and their roles

1. P. D. Olmsted and E. M. Terentjev, Mean-field nematic–smectic-A transition in a random polymer network, Physical Review E 53, 2444–2453 (1996). https://doi.org/10.1103/PhysRevE.53.2444
   Already in manuscript. Random crosslinks locally lock smectic registration; Eq. (2.1) has a cosine of the relative layer displacement at each crosslink. Supports microscopic phase pinning, not a uniform periodic aerogel. Its thermal N–SmA transition is different from our fixed-order athermal problem.

2. J. M. Adams and M. Warner, Elasticity of smectic-A elastomers, Physical Review E 71, 021708 (2005). https://doi.org/10.1103/PhysRevE.71.021708
   Derives nonlinear elastomer elasticity including a microscopic formulation with crosslink points confined in a corrugated potential. Strong bridge for layer–network registration locking. The direction of coupling differs from an imposed substrate on chain particles; not a derivation of our entire FK model.

3. R. L. Leheny et al., Smectic ordering in liquid-crystal–aerosil dispersions. I. X-ray scattering, Physical Review E 67, 011708 (2003). https://doi.org/10.1103/PhysRevE.67.011708
   Experimental 8CB in hydrogen-bonded aerosil gels. Results described by random-field strength varying linearly with aerosil density. Supports preparation-controlled pinning/disorder. Aerosil gel and aerogel should be distinguished; neither is thereby periodic.

4. D. M. Lambreva, B. I. Ostrovskii, H. Finkelmann and W. H. de Jeu, Disorder by Random Crosslinking in Smectic Elastomers, Physical Review Letters 93, 185702 (2004). https://doi.org/10.1103/PhysRevLett.93.185702
   SmA crosslink-density scan: weak crosslinking stabilizes layers, stronger crosslinking reduces coherent domains. Concentration changes disorder as well as constraint; do not identify it directly with uniform g. Author-institution record: https://ir.amolf.nl/pub/701

5. W. Guo and C. Bahr, Influence of anchoring strength on focal conic domains in smectic films, Physical Review E 79, 011707 (2009). https://doi.org/10.1103/PhysRevE.79.011707
   Genuine SmA films; substrate chemistry systematically changes anchoring strength and focal-conic-domain size. Boundary orientation anchoring is not a measured longitudinal phason gap.

6. A. Honglawan et al., Pillar-Assisted Epitaxial Assembly of Toric Focal Conic Domains of Smectic-A Liquid Crystals, Advanced Materials 23, 5519–5523 (2011). https://doi.org/10.1002/adma.201103008
   Periodic micropillar arrays organize SmA focal-conic domains. Geometry controls defect landscapes. Author-hosted paper: https://pages.jh.edu/dbeller3/resources/Papers/Honglawan--Adv-Mat--2011.pdf

7. A. Honglawan et al., Topographically induced hierarchical assembly and geometrical transformation of focal conic domain arrays in smectic liquid crystals, PNAS 110, 34–39 (2013). https://doi.org/10.1073/pnas.1214708109
   SmA experiments and elastic modeling: pillar geometry changes confinement and edge pinning of focal-conic-domain centers. Supports engineered periodic confinement, not the same defect or scale as our discommensurations. Author-hosted paper: https://pages.jh.edu/dbeller3/resources/Papers/Honglawan--PNAS--2013.pdf

8. Bharti and Debabrata Deb, Substrate induced freezing, melting and depinning transitions in two-dimensional liquid crystalline systems, PCCP 24, 5154–5163 (2022). https://doi.org/10.1039/D1CP04366H
   Direct numerical precedent: anisotropic Gay–Berne particles on a one-dimensional sinusoidal substrate exhibit substrate-dependent phases including modulated smectic organization. Structural depinning in this 2D model differs from our soliton translation-band gap. Useful for both motivation and novelty assessment.

9. R. Stannarius et al., Mechanical manipulation of molecular lattice parameters in smectic elastomers, PCCP 8, 2293–2298 (2006). https://doi.org/10.1039/B600839A
   Reversible mechanical changes of molecular layer dimensions support smart-material motivation. Strain can affect mismatch and elasticity together; not a demonstrated independent g control.

10. P. Beyer and R. Zentel, Photoswitchable Smectic Liquid-Crystalline Elastomers, Macromolecular Rapid Communications 26, 874–879 (2005). https://doi.org/10.1002/marc.200500093
    Light-responsive SmA/SmC* elastomers support a smart-material context. Photoinduced changes of phase temperatures are not evidence for our particular athermal depinning mechanism.

11. W. Renz and M. Warner, Layer Hopping by Chains in Polymeric Smectics?, Physical Review Letters 56, 1268 (1986). https://doi.org/10.1103/PhysRevLett.56.1268
    Already in manuscript. Supports confinement-induced kink-like polymer conformations, not periodic aerogel or measured phason depinning.

12. L. Radzihovsky and J. Toner, Smectic Liquid Crystals in Random Environments, Physical Review B 60, 206 (1999). https://doi.org/10.1103/PhysRevB.60.206
    Already in manuscript. Establishes why quenched random media cannot simply be equated with clean periodic confinement. https://arxiv.org/abs/cond-mat/9811105

## Proposed manuscript language, subject to review

Motivated by Smectic-A-like composite materials with adjustable matrix-mediated constraints, we study a clean reference model of competition between longitudinal elasticity and registration locking. Established studies of smectic networks, gels and patterned substrates motivate the coupling to a confining medium. Here a spatially coherent periodic potential deliberately isolates the locking mechanism; quenched variations in its amplitude and reference phase, characteristic of a random aerogel, are omitted. The dimensionless coupling g parameterizes the strength of this idealized constraint relative to elasticity. Its quantitative relation to matrix composition, strain or external stimuli is material dependent and is not calibrated in the present work.

Place a concise motivation paragraph in the Introduction, the explicit coherent-pinning assumption and parameter dictionary in the Model section, and the random-medium limitation in the Discussion. Do not claim that the cited material experiments have already observed our incommensurate phason-gap mechanism.

## Deferred GitHub reminder — explicitly requested by user

- Do not upload or publish anything now.
- The user has an existing personal GitHub repository and will provide its identity later.
- Remind the user when the manuscript's code, parameters, figure scripts and supporting data have been organized into a reproducible release, before finalizing the paper's code/data availability statement and submission package.
- At that milestone obtain the repository details and prepare a reviewable upload. Repository visibility and manuscript/media inclusion should follow the user's instructions at that time.
- This is a project-milestone reminder, not a scheduled external notification.
