# Five solitons along a straight chain

Open five_solitons_straight_chain.mp4 or its GIF counterpart. Each panel shows
all five solitons on the original periodic N643 chain, displayed straight.
Black beads are all actual particles at x=n+u; green ticks mark fixed substrate
minima. Colored tags identify the five cores; gray vertical guides show their
initial positions. The separate normalized bond-strain curves make each core
visible at the full-chain scale. Their height is not a transverse displacement.

Weak coupling shows collective travel of about12 substrate periods. Strong
coupling shows small bounded oscillations; its separate time-trace range makes
those visible without magnifying horizontal coordinates. No new dynamics was
computed. The movie uses actual saved nonlinear C frames and keeps the original
boundary condition. Frame and core-coordinate CSVs record every displayed time.

Three static frames are provided as PNG, PDF and SVG. inputs/ retains the exact
two source arrays and original metadata; source/ contains the rendering script.
To reproduce choose a fresh output directory and run animate_multisoliton.py
--source-run PATH_TO_THIS_FOLDER/inputs --out NEW_OUTPUT --ffmpeg PATH_TO_FFMPEG.
