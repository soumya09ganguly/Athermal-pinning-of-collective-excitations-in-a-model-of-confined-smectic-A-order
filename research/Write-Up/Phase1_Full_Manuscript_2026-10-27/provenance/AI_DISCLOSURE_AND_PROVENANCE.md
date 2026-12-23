# AI assistance: evidence and manuscript wording

Prepared 2026-10-27. This note records model metadata and publication guidance only; no private conversation text, authentication data, or unrelated session content was copied.

## What the available local record establishes

The local configuration currently contains no explicit `model` or `model_reasoning_effort` setting. This is not evidence of any historical default.

A project session whose recorded working directory was `C:\Smectic-A-Soliton` contains eight `turn_context` records dated 2026-10-16, between 08:22:50 and 08:30:41 UTC. All identify `gpt-6.1-sol`. The session metadata identifies the provider as OpenAI and the CLI version as 0.163.0. Its collaboration-mode reasoning-effort field is null throughout. A second, brief session from that date also identifies `gpt-6.1-sol` and null effort.

These records substantiate use of GPT-6.1 Sol in early project interactions. They do not establish the reasoning setting, and do not cover the later October 25–26 phason and trajectory developments. No claim that every campaign was designed with that exact model or with Ultra is supported by the available metadata.

For chronology, the archived phason campaign `runs/stage04_phason_pinning/results.json` records creation at 2026-10-25 06:38:19 UTC, and `runs/stage04_motion_pilot/motion_results.json` at 2026-10-26 08:08:40 UTC. Neither top-level results record has an AI model/version field. This observation concerns software-development provenance only; the physical inputs and outputs have their own numerical metadata.

Official documentation identifies GPT-6.1 Sol by the identifier `gpt-6.1-sol`. It describes Ultra as a client reasoning/parallel-agent setting, not part of the model-version identifier. Documentation about current product capabilities cannot establish a past session configuration.

Official source: https://learn.chatgpt.com/docs/models (opened and checked 2026-10-27).

## Recommended Methods paragraph for this review draft

> Numerical protocols, simulation software, and analysis and visualization workflows were developed with assistance from OpenAI Codex. The assistance included translating the physical model into C and Python implementations, developing equilibrium and normal-mode calculations, preparing reproducible parameter sweeps and validation checks, and analyzing collective-motion observables. The trajectories and eigenpairs reported here were computed by the explicit numerical solvers described above; they were not generated as language-model predictions. The human authors directed the physical questions and retain responsibility for the scientific interpretation and final manuscript. Available early-session records identify GPT-6.1 Sol (`gpt-6.1-sol`); an exact model and reasoning-setting record for every later development session is not available.

The final sentence may be shortened to an appendix or software-provenance note if the main Methods becomes unwieldy. Retain the absence of complete historical records somewhere in the review package. Do not write that Ultra was documented when it was not. This is the current evidence-based alternative to the user's proposed model specification, not a refusal to credit the contribution.

Do not assert that the authors have completed every human review step while that critical review is still ongoing. The final submission version should state the actual author verification, for example reviewing solver equations and implementation, checking force/eigenpair residuals and convergence, independently examining data-to-figure correspondence, and approving scientific claims. Automated cross-checks support that review but do not replace the authors' judgment.

## Recommended Acknowledgments paragraph

> OpenAI Codex also assisted with literature organization, equation-based exposition, manuscript drafting, and figure-script development. The authors reviewed and revised the resulting scientific content and are responsible for the submitted article.

The past-tense review statement is appropriate only after the human authors have actually completed that review. In the present working draft it is a submission-stage declaration to verify, not a certified statement that review is already complete.

## Figure captions

For newly scripted scientific figures, a concise blanket statement in Methods can describe deterministic plotting from archived data. APS policy additionally asks that AI assistance in figure generation be explained in the caption; a short factual caption sentence can say:

> Plotting code was developed with assistance from OpenAI Codex; all plotted quantities were calculated from the archived numerical data.

For an explanatory schematic replace the second clause appropriately, e.g. “the schematic represents the effective model and is not a simulation of a three-dimensional director field.” No image-generation model was used for these existing data plots.

## APS policy checked

https://journals.aps.org/authors/appropriate-use-ai-tools (opened 2026-10-27) requires disclosure of substantive AI use, including tool/version, role, direction, and verification. Research assistance belongs in Methods; other substantive manuscript assistance belongs in Acknowledgments; figure-generation assistance belongs in captions. AI systems cannot be authors. The human authors are accountable for accuracy. These statements summarize current policy; check again near submission.

## Outstanding provenance item

If historical session metadata for later development is supplied or becomes available, update this note and the model/version sentence. Do not infer those settings from the present model picker, the user's recollection of a preferred setting, or today's configuration. No scientific solver output depends on accepting a language model's numerical prediction.

## Deferred repository reminder

The user has requested a reminder when the reproducible code, data, figure scripts, and movie package is ready and before the final availability statement is fixed. Obtain the user's existing GitHub repository details at that milestone. No upload or publication is authorized in this writing phase and none has been performed by this task.
