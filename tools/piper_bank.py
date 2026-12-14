"""Build a Tracked C bank from one clean rising stroke."""
import argparse
import numpy as np
from scipy.signal import hilbert, find_peaks, butter, sosfiltfilt
from scipy.ndimage import gaussian_filter1d as smooth
from math import gcd
from scipy.io import wavfile
from scipy.signal import resample_poly

SR = 48000


def read(path):
    rate, x = wavfile.read(path)
    kind = x.dtype.kind
    scale = 2 ** (8*x.itemsize-1)
    x = x.astype(float)
    if kind == 'u':
        x -= scale
    if kind in 'iu':
        x /= scale
    if x.ndim == 2:
        x = x.mean(axis=1)
    if not x.size or not np.isfinite(x).all() or not np.any(x):
        raise ValueError(f'Invalid or silent recording {path}')
    d = gcd(rate, SR)
    x = resample_poly(x, SR//d, rate//d)
    onset = np.argmax(abs(x) >= .015 * abs(x).max())
    return x[onset:]


def track(x):
    """Follow a continuous bass peak in 48 ms frames every 4 ms."""
    from scipy.signal import find_peaks
    half = 1152
    hop = 192
    times = np.arange(half, len(x)-half+1, hop)
    if len(times) < 10:
        raise ValueError("Stroke too short for bass tracking.")
    window = np.hanning(2*half)
    paths, levels = [], []
    for i in times:
        mag = abs(np.fft.rfft(x[i-half:i+half]*window, SR))[:520]
        peaks = find_peaks(mag)[0]
        peaks = peaks[(peaks >= 38) & (peaks <= 480)]
        if not len(peaks):
            if paths:
                break
            raise ValueError("No clear bass peak at the attack.")
        if paths:
            costs = abs(np.log2(peaks/paths[-1]))
            j = peaks[np.argmax(mag[peaks]*np.exp(-6*costs))]
            if abs(np.log2(j/paths[-1])) > .18:
                break
        else:
            j = peaks[np.argmax(mag[peaks])]
        if levels and mag[j] < .022*max(levels):
            break
        paths.append(j)
        levels.append(mag[j])
    if len(paths) < 10:
        raise ValueError("Lost the bass peak early. Use a clean isolated stroke.")
    return times[:len(paths)], smooth(np.array(paths, float), 1.5), np.array(levels)


def detect(b):
    times, hz, levels = track(b)
    # Largest contiguous upward excursion after the initial transient.
    low = np.minimum.accumulate(hz)
    peak = int(np.argmax(hz/low))
    start = int(np.argmin(hz[:peak+1]))
    if peak-start < 6 or hz[peak]/hz[start] < 1.06:
        raise ValueError("No sustained upward bend detected.")
    floor = hz[start]
    near = np.flatnonzero(hz[start:peak] <= floor*1.018)
    onset = start + near[-1]
    root = np.median(hz[max(start, onset-12):onset+1])
    upper = hz[peak]
    if upper/root < 1.055:
        raise ValueError("Too little usable bend for extrapolation.")
    return times, hz, levels, onset, peak, root, upper


def build(b, seeds=(189, 256)):
    """Recover a 1 s impact and three analytic bands with separate pitch paths."""
    ti, f, levels, s, e, root, top = detect(b)
    if ti[s] < 0.35 * SR or top / root < 1.46:
        raise ValueError('Use a stroke with 350 ms of steady tone and a rise of at least 6.6 semitones.')
    if ti[e] + 1680 >= len(b):
        raise ValueError('Leave at least 35 ms after the measured peak.')
    root = float(round(root, 2))
    if not 55 <= root <= 160:
        raise ValueError('Expected a bass stroke between 55 and 160 Hz.')
    ratio = root / 92
    b = np.pad(b, (0, max(0, SR - len(b))))
    T = ti[:e + 1] / SR
    F = f[:e + 1]

    def measure(x):
        tt, h, _ = track(x)
        phase = 2 * np.pi * np.cumsum(np.interp(np.arange(len(x)), tt, h)) / SR
        out = []
        for i in ti[:e + 1]:
            w = np.arange(-1152, 1152)
            win = np.hanning(len(w))
            z = np.exp(1j * phase[i + w, None] * np.arange(1, 4))
            A = np.c_[z.real, z.imag, z.real[:, 0] * w / 1152, z.imag[:, 0] * w / 1152, np.ones(len(w))]
            c = np.linalg.lstsq(win[:, None] * A, win * x[i + w], rcond=None)[0]
            out.append(abs(c[:3] + 1j * c[3:6]))
        return 20 * np.log10(np.maximum(out, 1e-06))
    B = measure(b)
    tr = (T >= 0.06) & (T < 0.348)
    X = np.c_[np.ones(len(T)), T]
    pred = X @ np.linalg.lstsq(X[tr], B[tr], rcond=None)[0]
    t = np.arange(SR) / SR

    def ramp(a, b):
        return np.sin(0.5 * np.pi * np.clip((t - a) / (b - a), 0, 1)) ** 2

    def lp(f):
        return sosfiltfilt(butter(6, f, fs=SR, output='sos'), b)[:SR]
    a, m, h = map(lp, ratio * np.array([135, 220, 315]))
    pieces = [a, m - a, h - m]
    impact = (b[:SR] - h) * (1 - ramp(0.18, 0.32))
    bases = []
    for y in pieces:
        z = hilbert(np.pad(y, 4096))[4096:-4096]
        j = round(0.31 * SR)
        phase = np.unwrap(np.angle(z))
        rate = np.polyfit(t[j - 2880:j], phase[j - 2880:j], 1)[0]
        decay = np.clip(-np.polyfit(t[7200:j], np.log(abs(z[7200:j]) + 1e-08), 1)[0], 1.9, 15)
        tail = z[j] * np.exp((1j * rate - decay) * (t - t[j]))
        bases.append(z * (1 - ramp(0.292, 0.327)) + tail * ramp(0.292, 0.327))

    def curve(x, vals, cap):
        keep = (T >= T[s] - 0.008) & (F <= cap)
        p = 12 * np.log2(F[keep] / root)
        v = smooth(vals, 2)[keep]
        v -= v[0]
        q = 12 * np.log2(x / root)
        out = np.interp(q, p, v)
        if len(p[p > 6]) >= 2:
            slope = np.clip(np.polyfit(p[p > 6], v[p > 6], 1)[0], -3, 0)
            out += slope * 3 * np.tanh(np.maximum(q - p[-1], 0) / 3)
        return out
    times, hz, sr = (ti, f, SR)
    angles = 2 * np.pi * np.cumsum(np.interp(np.arange(len(b)), times, hz)) / sr
    w = np.arange(-1680, 1681)

    def spec(i):
        x = b[i + w]
        win = np.blackman(len(w))
        z = np.exp(1j * angles[i + w])
        A = np.array([z.real, z.imag, z.real * w / 1680, z.imag * w / 1680, np.ones(len(w))]).T
        co = np.linalg.lstsq(win[:, None] * A, win * x, rcond=None)[0]
        return abs(np.fft.rfft(win * (x - A @ co), sr))[:650] / win.sum() * 2
    Y = {i: spec(ti[i]) for i in range(4, e + 1)}

    def path(seed):
        pts = []
        prev = seed
        for i in range(s, e + 1):
            y = Y[i]
            j = find_peaks(y)[0]
            j = j[(abs(j - prev) < 9) & (y[j] >= 0.0001 * max(abs(b[:4800])) / 0.0762887)]
            if not len(j):
                break
            k = j[np.argmax(y[j])]
            prev = k + 0.5 * (y[k - 1] - y[k + 1]) / (y[k - 1] - 2 * y[k] + y[k + 1])
            pts.append([F[i], prev, 20 * np.log10(y[k]), T[i]])
        if len(pts) < 6 or pts[-1][0] - pts[0][0] < 1:
            raise ValueError(f'Insufficient independent peak data near {seed} Hz.')
        a = np.array(pts)
        ix = np.flatnonzero((T >= 0.14) & (T <= 0.344))
        vals = [20 * np.log10(max(Y[i][seed - 12:seed + 13])) for i in ix]
        rate = np.polyfit(T[ix], vals, 1)[0]
        a[:, 2] -= rate * (a[:, 3] - a[0, 3])
        a[:, 1:3] = smooth(a[:, 1:3], 1.7, axis=0)
        a[:, 2] -= a[0, 2]
        print(f'Upper path {a[0, 1]:.1f} to {a[-1, 1]:.1f} Hz, measured through {a[-1, 0]:.1f} Hz bass')
        return a
    paths = [path(round(seed * ratio)) for seed in seeds]

    def follow(h, a, extend):
        p = 12 * np.log2(a[:, 0] / root)
        q = 12 * np.log2(h / root)
        sel = p > p[-1] * 0.4
        extra = np.maximum(q - p[-1], 0)
        vals = []
        for j in (1, 2):
            y = np.log2(a[:, j]) if j == 1 else a[:, j]
            trend = np.polyfit(p[sel], y[sel], 1)[0]
            if j == 1:
                trend = np.clip(trend, 0, 0.105)
            else:
                trend = np.clip(trend, -2, 0)
            v = np.interp(q, p, y)
            if extend:
                v += trend * 6 * np.tanh(extra / 6)
            vals.append(2 ** v if j == 1 else v)
        return vals
    pitch = np.arange(24001) / 1000
    x = root * 2 ** (pitch / 12)
    gain = np.clip(curve(x, B[:, 0] - pred[:, 0], top + 0.01), -26, 5)
    table = [gain]
    for path_data in paths:
        fr, g = follow(x, path_data, True)
        table.extend([fr - path_data[0, 1], g])
    edge = 12 * np.log2(top / root)
    tail = 1 - ramp(0.89, 1)
    audio = [impact * tail, ramp(0.012, 0.19)]
    for z in bases:
        audio.extend([z.real * tail, z.imag * tail])
    print(f'Root {root:.2f} Hz, measured rise {edge:.2f} st')
    data = np.r_[93003, SR, root, edge, paths[0][-1, 0], paths[1][-1, 0], np.array(table).T.ravel(), np.array(audio).ravel()]
    if not np.isfinite(data).all():
        raise ValueError('Invalid analysis data.')
    return data

if __name__ == "__main__":
    from pathlib import Path
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bent")
    parser.add_argument("output", nargs="?", default="PiPeR-C.txt")
    parser.add_argument("--seeds", nargs=2, type=float, default=[189, 256],
                        help="Initial upper peak estimates in Hz at a 92 Hz root")
    args = parser.parse_args()
    if Path(args.bent).resolve() == Path(args.output).resolve():
        parser.error("Choose a separate output file.")
    try:
        bank = build(read(args.bent), args.seeds)
        np.savetxt(args.output, bank, fmt="%.12f")
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
