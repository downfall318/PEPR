# PiPeR

Pitch-Bent Percussion Resynthesizer

A monophonic REAPER JSFX instrument using the cleaned bent stroke. Select Tracked C under Stroke model to reproduce the original version C. It contains a separately playable impact and three complex audio bands. Each resonance band advances in real time with its own continuous phase offset. No open WAV is needed.

## Play

1. In REAPER choose Options > Show REAPER resource path. Merge the Effects and Data directories into that folder. Keep the subdirectories intact.
2. Restart REAPER or rescan, then insert **JS: PiPeR - Tracked C**. Choose PiPeR-C.txt under Response bank. The display should show 92.0 to 155.4 Hz.
3. Play MIDI note 36 and send pitch wheel on the same channel. Manual range defaults to ±16 semitones. Full detected range maps full upward travel to the measured bass peak.

**JS: PiPeR - Tracked C Bend AM** is a standalone alternative with a Bend amplitude modulation slider. It uses the same bank. The Stroke model selector and Six modes below apply only to PiPeR.jsfx.

## Stroke model

Change modes before the next strike.

- **Six live** (default) uses the wheel and note for pitch. Try note 36 with a fast upward wheel move from 60 to 200 ms. A centered wheel plays a straight note.
- **Six reference bend** recreates the fitted fast stroke automatically. Use PiPeR-C.txt, root 36, note 36, centered wheel, CC7 at 127, Attack reduction at 0%, Attack pitch follow and Six resonance level at 100%. The wheel transposes the fitted bend. Avoid doubling the bend with MIDI.
- **Tracked C** keeps the original one-second instrument and its pitch-dependent damping. Use this for longer gestures.

Both Six modes use a sine bass with a measured gain envelope and a bank attack that fades into six oscillators from 50 to 80 ms. Their complex amplitude and phase curves use cubic interpolation at 4 ms intervals. **Six resonance level** scales only these oscillators. The trajectories and roughly 505 ms stroke length are fitted to one recording. Notes and bends change phase continuously at fixed envelope timing within a hit. The reference mode uses separate measured trajectories for bass and attack. A custom bank changes the attack but does not retrain the six oscillators.

**Bend smoothing (ms per stage)** filters wheel movements before they change pitch and resonance levels. Two smoothing stages at the default 2 ms each give about 4 ms of lag on a steady sweep. Set 0 for the original response or try 4 ms for sparse MIDI events. Each new strike starts at the current wheel position.

**Attack pitch follow (%)** sets how much of the note offset and smoothed wheel bend reaches the impact. At 100% (default) the impact follows chromatically. At 50% an octave moves it six semitones. At 0% the original fixed impact plays. The setting takes effect on the next hit. Try notes 36, 37 and 48, then move the wheel during the first 100 ms of a hit.

The impact changes playback speed continuously. An octave up shortens its 320 ms window to 160 ms. Stretched impacts fade out by 450 ms. Extremely fast reads fade between 14 and 16 source samples per output sample to limit aliasing. The three resonance bands retain their original timing. Existing Tracked C banks work unchanged.

**MIDI CC7 (Volume)** scales only the impact on the note's MIDI channel. Draw the CC7 lane in REAPER's MIDI editor. Set Attack reduction to 0% for full control. CC7 defaults to 127 (full available impact), 64 gives about half amplitude and 0 removes the impact. Values persist across hits. Changes at note onset apply immediately and later changes use 2 ms smoothing. The instrument consumes CC7.

**Attack reduction (%)** lowers the impact while leaving the three pitched bands unchanged. The default of 0% preserves the original stroke. Try 50% to halve the impact amplitude or 100% to hear the pitched bands alone. The pitched bands can still have an audible onset.

Every note-on restarts the selected stroke. Note-off allows decay. The bass follows note and wheel. In Tracked C, the two upper frequency and gain paths are measured independently through bass pitches of 116 and 108 Hz respectively, then extended using bounded trends. Above +24 semitones the upper offsets and gain curves hold their last values. **Upper resonances below root** defaults to **Follow pitch (B)**. When the combined note and pitch bend fall below the root, the two upper bands shift proportionally with the bass. This uses 187 and 254 Hz at a 92 Hz root, scaled for other banks. Select **Fixed (A)** to reproduce the original below-root behavior. Both settings use the same measured paths at and above the root. Release follows the same curves in reverse.

## Create other sounds

The new picker uses Data/PiPeR. Earlier response92 banks have a different format. Leave them in their old folder. To rebuild a sound use a single clean rising WAV with a stable start of at least 350 ms, an upward bend of at least 6.6 semitones and two identifiable upper peaks. The analysis is tuned for the supplied stroke. Some other drums will need different seeds or may fail tracking.

From the extracted folder on Windows run these commands.

```cmd
py -m pip install numpy scipy
py tools/piper_bank.py "my bent.wav" Data/PiPeR/Deep.txt
```

For manual peak selection add `--seeds 189 256` with your two initial upper frequencies scaled to a 92 Hz root. Use a distinct output name for each sound. Toggle Reload bank off and on when replacing an existing file. Restart REAPER if new filenames are missing.

Playback requires no Python.
