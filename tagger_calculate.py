#!/usr/bin/env python3
"""Python translation of juegcal4RT1vX2.f for the new 408-channel FPD.

The old pre-2017 FPD geometry has intentionally been omitted.  The numerical
model follows the Fortran program closely: field interpolation, new FPD
geometry, ray tracing through the spectrometer, and the 2019 phenomenological
energy corrections are retained.
"""

from __future__ import annotations

import argparse
import math
import signal
from dataclasses import dataclass
from typing import Callable, Iterable


KZ = 29.979613e-02
E_REST = 0.511


def cosd(angle: float) -> float:
    return math.cos(math.radians(angle))


def sind(angle: float) -> float:
    return math.sin(math.radians(angle))


def acosd(value: float) -> float:
    return math.degrees(math.acos(value))


def atand(value: float) -> float:
    return math.degrees(math.atan(value))


def momentum(total_energy: float) -> float:
    return math.sqrt(total_energy * total_energy - E_REST * E_REST)


def energy(momentum_value: float) -> float:
    return math.sqrt(momentum_value * momentum_value + E_REST * E_REST)


def repeat(value: float, count: int) -> list[float]:
    return [value] * count


XB = [-21.0, -15.0, -9.0, -3.0, 3.0, 9.0, 15.0, 21.0]
YB = [4.0, -4.0, 4.0, -4.0, 4.0, -4.0, 4.0, -4.0]
NEW_WIDTH = 6.0

NMX_D = [
    72.850, 138.783, 207.170, 278.0545, 351.481, 427.480, 506.063,
    587.2475, 671.034, 757.405, 846.350, 937.8395, 1031.8325,
    1128.2775, 1227.120, 1328.2905, 1431.7105, 1537.2875, 1644.9245,
    1754.509, 1865.924, 1979.0325, 2093.6945, 2209.7595, 2327.0665,
    2445.443, 2564.7085, 2684.6765, 2805.146, 2925.9065, 3046.748,
    3167.4585, 3287.837, 3407.6625, 3526.7245, 3644.8105, 3761.714,
    3877.234, 3991.1895, 4103.406, 4213.731,
]

NTHETA_D = (
    repeat(43.6147, 8) + repeat(45.7023, 8) + repeat(47.6208, 8)
    + repeat(49.3846, 8) + repeat(51.0091, 8) + repeat(52.5069, 8)
    + repeat(53.8892, 8) + repeat(55.1653, 8) + repeat(56.3425, 8)
    + repeat(57.4292, 8) + repeat(58.4345, 8) + repeat(59.3598, 8)
    + repeat(60.2157, 8) + repeat(61.0012, 8) + repeat(61.7240, 8)
    + repeat(62.3868, 8) + repeat(62.9945, 8) + repeat(63.5484, 8)
    + repeat(64.0499, 8) + repeat(64.5026, 8) + repeat(64.9091, 8)
    + repeat(65.2692, 8) + repeat(65.5842, 8) + repeat(65.8565, 8)
    + repeat(66.0861, 8) + repeat(66.2730, 8) + repeat(66.4172, 8)
    + repeat(66.5186, 8) + repeat(66.5797, 8) + repeat(66.5956, 8)
    + repeat(66.5675, 8) + repeat(66.4978, 8) + repeat(66.3805, 8)
    + repeat(66.2155, 8) + repeat(66.0030, 8) + repeat(65.7429, 8)
    + repeat(65.4291, 8) + repeat(65.0665, 8) + repeat(64.6491, 8)
    + repeat(64.1781, 8) + repeat(63.6558, 8)
)

NYMX_Y = [
    117.28650, 177.86900, 216.28950, 269.63600, 317.38150,
    361.41850, 418.81000, 456.68350, 515.5870, 575.74350,
]
NYMY_Y = [80.00000, 33.00000, 100.00000, 33.00000, 100.00000,
          33.00000, 105.00000, 45.00000, 85.00000, 120.00000]
NYTHETA_Y = (
    repeat(-15.85395, 8) + repeat(-11.03062, 8) + repeat(-6.53498, 8)
    + repeat(-2.32790, 8) + repeat(1.62088, 8) + repeat(5.29509, 8)
    + repeat(8.71816, 8) + repeat(11.86561, 8) + repeat(14.82702, 8)
    + repeat(17.46902, 8)
)


@dataclass
class Spectrometer:
    eb: float = 855.511
    e0: float = 458.311
    s0x: float = 100.0
    lq: float = 138.0
    sd: float = 283.0
    rhob: float = 2759.599464
    r2: float = -8021.0
    phi0: float = 74.78526
    alph20: float = -51.16861
    ibend: int = -1

    b1: float = 0.0
    six: float = 0.0
    x10: float = 0.0
    y10: float = 0.0
    phi: float = 0.0
    rho: float = 0.0


@dataclass
class ChannelResult:
    channel: int
    output_channel: int
    electron_energy: float
    correction: float
    eg_low: float
    eg_high: float
    eg: float
    width: float
    overlap: float | None


def field_correction(bnmr: float) -> float:
    if bnmr >= 1.89563:
        return -0.033150888 * bnmr + 1.059413079
    if bnmr >= 1.83400:
        return -0.014692682 * bnmr + 1.024423149
    if bnmr >= 1.57037:
        return -0.025647248 * bnmr + 1.044513823
    if bnmr >= 1.44300:
        return -0.020313763 * bnmr + 1.036138278
    if bnmr >= 1.199669:
        return -0.003051867 * bnmr + 1.011229268
    if bnmr >= 1.057000:
        return 0.002102040387 * bnmr + 1.005046363
    if bnmr >= 1.025170:
        return -0.011032485 * bnmr + 1.018929557
    if bnmr >= 0.7545836:
        return 0.011341009 * bnmr + 0.995992921
    return 0.000247106914 * bnmr + 1.004364198


def basic_module_points() -> tuple[list[float], list[float]]:
    nx_d: list[float] = []
    ny_d: list[float] = []
    for index in range(328):
        module = index // 8
        element = index % 8
        theta = NTHETA_D[index]
        nx_d.append(XB[element] * cosd(theta) + YB[element] * sind(theta) + NMX_D[module])
        ny_d.append(-XB[element] * sind(theta) + YB[element] * cosd(theta))
    return nx_d, ny_d


def yoke_points() -> tuple[list[float], list[float]]:
    nyx_y: list[float] = []
    nyy_y: list[float] = []
    for index in range(80):
        module = index // 8
        element = index % 8
        theta = NYTHETA_Y[index]
        nyx_y.append(XB[element] * cosd(theta) + YB[element] * sind(theta) + NYMX_Y[module])
        nyy_y.append(-XB[element] * sind(theta) + YB[element] * cosd(theta) + NYMY_Y[module])
    return nyx_y, nyy_y


def detector_points() -> tuple[list[float], list[float], list[float]]:
    nx0, ny0, ngrad = -840.2987, 810.7565, -0.820849586
    nyx0, nyy0, nyangle = -444.6300, 366.6000, 117.9570

    nx_d, ny_d = basic_module_points()
    nangle = atand(ngrad) + 180.0
    main_x = [x * cosd(nangle) - y * sind(nangle) + nx0 for x, y in zip(nx_d, ny_d)]
    main_y = [x * sind(nangle) + y * cosd(nangle) + ny0 for x, y in zip(nx_d, ny_d)]

    nyx_y, nyy_y = yoke_points()
    yoke_x = [x * cosd(nyangle) - y * sind(nyangle) + nyx0 for x, y in zip(nyx_y, nyy_y)]
    yoke_y = [x * sind(nyangle) + y * cosd(nyangle) + nyy0 for x, y in zip(nyx_y, nyy_y)]

    positions_x = yoke_x + main_x
    positions_y = yoke_y + main_y
    edge_angles = [(-theta + nyangle) for theta in NYTHETA_Y] + [(-theta + nangle) for theta in NTHETA_D]
    return positions_x, positions_y, edge_angles


def intersections(
    a: float, b: float, rad1: float, c: float, d: float, rad2: float, iopt: int
) -> list[tuple[float, float]]:
    if iopt == 1:
        pn = rad1 * rad1 - rad2 * rad2 - a * a - b * b + c * c + d * d
        pd = 2.0 * (c - a)
        p = pn / pd
        q = (d - b) / (c - a)
    elif iopt == 2:
        if rad2 in (90.0, 270.0):
            p = c
            q = 0.0
        elif rad2 in (0.0, 180.0):
            p = d
            q = 0.0
        else:
            tand = sind(rad2) / cosd(rad2)
            p = c - d / tand
            q = -1.0 / tand
    else:
        raise ValueError(f"Unsupported intersection option: {iopt}")

    if iopt == 2 and rad2 in (0.0, 180.0):
        alpha = 1.0
        beta = -2.0 * a
        gamma = a * a + (d - b) ** 2 - rad1 * rad1
    else:
        alpha = 1.0 + q * q
        beta = 2.0 * (q * (p - a) + b)
        gamma = (p - a) ** 2 + b * b - rad1 * rad1

    discriminant = beta * beta - 4.0 * alpha * gamma
    if discriminant < 0.0:
        return []

    root = math.sqrt(discriminant)
    yp1 = (beta + root) / (2.0 * alpha)
    yp2 = (beta - root) / (2.0 * alpha)
    xp1 = p - q * yp1
    xp2 = p - q * yp2

    if iopt == 2 and rad2 in (0.0, 180.0):
        return [(yp1, xp1), (yp2, xp2)]
    return [(xp1, yp1), (xp2, yp2)]


def raytrak(spec: Spectrometer, target_x: float, target_y: float, pcal: float) -> float:
    spec.rho = pcal / (KZ * spec.b1)

    if spec.r2 == 0.0:
        slope = 90.0 * (1 + spec.ibend) - spec.ibend * (spec.phi0 - spec.alph20)
        pts = intersections(spec.ibend * spec.rho, spec.six, spec.rho, spec.x10, spec.y10, slope, 2)
    else:
        e2 = spec.x10 - spec.ibend * spec.r2 * sind(spec.phi0 - spec.alph20)
        f2 = spec.y10 - spec.r2 * cosd(spec.phi0 - spec.alph20)
        pts = intersections(e2, f2, spec.r2, spec.ibend * spec.rho, spec.six, spec.rho, 1)

    if not pts:
        return 1.0e60

    (x1a, y1a), (x1b, y1b) = pts
    ta = (x1a - spec.x10) ** 2 + (y1a - spec.y10) ** 2
    tb = (x1b - spec.x10) ** 2 + (y1b - spec.y10) ** 2
    x1, y1 = (x1b, y1b) if ta > tb else (x1a, y1a)

    arg = 1.0 - spec.ibend * x1 / spec.rho
    arg = max(-1.0, min(1.0, arg))
    spec.phi = acosd(arg)

    s1x = (target_x - x1) / cosd(90.0 - spec.ibend * spec.phi)
    yi = y1 + s1x * sind(90.0 - spec.phi)
    return (yi - target_y) ** 2


def minimize_golden(func: Callable[[float], float], lo: float, hi: float, tol: float) -> float:
    inv_phi = (math.sqrt(5.0) - 1.0) / 2.0
    inv_phi2 = (3.0 - math.sqrt(5.0)) / 2.0
    a, b = lo, hi
    h = b - a
    if h <= tol:
        return (a + b) / 2.0

    c = a + inv_phi2 * h
    d = a + inv_phi * h
    yc = func(c)
    yd = func(d)

    while h > tol:
        if yc < yd:
            b = d
            d = c
            yd = yc
            h = inv_phi * h
            c = a + inv_phi2 * h
            yc = func(c)
        else:
            a = c
            c = d
            yc = yd
            h = inv_phi * h
            d = a + inv_phi * h
            yd = func(d)
    return (a + b) / 2.0


def fit_momentum(spec: Spectrometer, target_x: float, target_y: float, pbeam: float) -> float:
    pmin = 0.06 * pbeam
    pmax = pbeam
    tol = 0.00001 * pmin + 0.001
    return minimize_golden(lambda p: raytrak(spec, target_x, target_y, p), pmin, pmax, tol)


def phenomenological_correction(channel: int, bnmr: float, b1: float) -> float:
    npch = float(channel)
    ncrn10 = -1.7100 if channel < 214 else npch * npch * 1.168573e-04 - npch * 4.501057e-02 + 2.573903
    ncrn9 = npch * 8.232954e-03 - 2.275023
    ncrn8 = npch * 6.449434e-03 - 1.800694
    ncrn7 = -npch * npch * 7.762688e-05 + npch * 1.788940e-02 + 0.5900956
    ncrn6 = 1.783 if channel < 190 else -npch * npch * 9.142477e-05 + npch * 1.934103e-02 + 1.447485
    ncrn5 = -npch * npch * 6.377873e-05 + npch * 1.768100e-02 + 0.5389612
    ncrn4 = -npch * npch * 3.479720e-05 + npch * 4.377378e-03 + 1.676385
    ncrn3 = -npch * npch * 4.031953e-05 + npch * 7.831588e-03 + 1.274033

    if bnmr < 1.025170:
        return ncrn3 * b1 / 1.032981
    if bnmr < 1.057000:
        return ncrn3 + (ncrn4 - ncrn3) * (bnmr - 1.025170) / 0.03183
    if bnmr < 1.199669:
        return ncrn4 + (ncrn5 - ncrn4) * (bnmr - 1.057000) / 0.142669
    if bnmr < 1.443000:
        return ncrn5 + (ncrn6 - ncrn5) * (bnmr - 1.1996697) / 0.243331
    if bnmr < 1.570370:
        return ncrn6 + (ncrn7 - ncrn6) * (bnmr - 1.443000) / 0.12737
    if bnmr < 1.834000:
        return ncrn7 + (ncrn8 - ncrn7) * (bnmr - 1.570370) / 0.26363
    if bnmr < 1.895630:
        return ncrn8 + (ncrn9 - ncrn8) * (bnmr - 1.834000) / 0.06163
    return ncrn9 + (ncrn10 - ncrn9) * (bnmr - 1.895630) / 0.05907


def calculate(bnmr: float, ebeam_mami: float) -> tuple[list[ChannelResult], dict[str, float]]:
    spec = Spectrometer()
    pb = momentum(spec.eb)
    bcorr = field_correction(bnmr)
    spec.b1 = bcorr * bnmr
    bfield = momentum(spec.eb) / (KZ * spec.rhob)
    sfac = spec.b1 / bfield
    pbeam = pb * sfac

    spec.six = spec.s0x + spec.lq + spec.sd
    p0 = sfac * momentum(spec.e0)
    rho0 = p0 / (KZ * spec.b1)
    spec.x10 = spec.ibend * (rho0 - rho0 * cosd(spec.phi0))
    spec.y10 = spec.six + rho0 * sind(spec.phi0)

    xs, ys, edge_angles = detector_points()
    centre_p: list[float] = []
    near_p: list[float] = []
    far_p: list[float] = []

    for x, y, edge_angle in zip(xs, ys, edge_angles):
        centre_p.append(fit_momentum(spec, x, y, pbeam))
        near_p.append(fit_momentum(
            spec,
            x + 0.5 * NEW_WIDTH * cosd(edge_angle),
            y + 0.5 * NEW_WIDTH * sind(edge_angle),
            pbeam,
        ))
        far_p.append(fit_momentum(
            spec,
            x - 0.5 * NEW_WIDTH * cosd(edge_angle),
            y - 0.5 * NEW_WIDTH * sind(edge_angle),
            pbeam,
        ))

    results: list[ChannelResult] = []
    for index, (pc, p_near, p_far) in enumerate(zip(centre_p, near_p, far_p)):
        channel = index + 1
        output_channel = 408 - channel
        electron_energy = energy(pc)
        corr = phenomenological_correction(channel, bnmr, spec.b1)
        eg = ebeam_mami - electron_energy + corr
        eg_hi = ebeam_mami - energy(p_far) + corr
        eg_lo = ebeam_mami - energy(p_near) + corr
        overlap = None
        if index > 0:
            overlap = energy(near_p[index - 1]) - energy(far_p[index])
        results.append(ChannelResult(
            channel, output_channel, electron_energy, corr, eg_lo, eg_hi, eg, eg_hi - eg_lo, overlap
        ))

    meta = {
        "bcorr": bcorr,
        "b1": spec.b1,
        "pbeam": pbeam,
        "x10": spec.x10,
        "y10": spec.y10,
        "rho0": rho0,
    }
    return results, meta


def correction_message(bnmr: float) -> str:
    if bnmr < 1.025170:
        return "As field is < 1.02517T used additive correction scaled by EUF from corrn for 855MeV"
    if bnmr < 1.057000:
        return "Additive correction interpolated between measurements at 1.02517 and 1.057 T."
    if bnmr < 1.199669:
        return "Additive correction interpolated between measurements at 1.057 and 1.199669 T."
    if bnmr < 1.443000:
        return "Additive correction interpolated between measurements at 1.199669 and 1.443 T."
    if bnmr < 1.570370:
        return "Additive correction interpolated between measurements at 1.443 and 1.57037 T."
    if bnmr < 1.834000:
        return "Additive correction interpolated between measurements at 1.57037 and 1.834 T."
    if bnmr < 1.895630:
        return "Additive correction interpolated between measurements at 1.834 and 1.89563 T."
    return "Additive correction interp or extrap from measurements at 1.89563 & 1.9547 T."


def write_printed_output(path: str, rows: Iterable[ChannelResult], bnmr: float, ebeam_mami: float, meta: dict[str, float]) -> None:
    output_rows = sorted(rows, key=lambda row: row.output_channel)
    with open(path, "w", encoding="ascii") as out:
        out.write("juegcal4RT1vX2 Python translation: For NEW Focal Plane Detector installed Dec 2017\n")
        out.write("Main beam (TOTAL) energy = %9.4f MeV, [from tagger %9.4f MeV/c].\n\n" % (ebeam_mami, meta["pbeam"]))
        out.write("NMR reading = %9.7f Interpolated NMR factor,f ( BCORR)=%11.8f\n" % (bnmr, meta["bcorr"]))
        out.write("  (Equivalent uniform field = %9.7f Tesla) IOPT = 5\n\n" % meta["b1"])
        out.write("NEW (since Dec 2017) FPD GEOMETRY:\n")
        out.write("Basic module : Clusterkopf (Ahrens 12/1/18)\n")
        out.write("Main (Yoke) module layout: tagger_ladder_new_r 8/1/18 (endjochdjt 24/4/18) Ahrens\n")
        out.write("Main modules x-axis origin,gradient in radiator frame from Martel Jan 2019 survey:\n")
        out.write(" NX0 =  -840.299 , NY0 =   810.756 , NGRAD = -0.820850\n")
        out.write(" YOKE  modules x-axis origin, angle Ahrens 24/4/18:\n")
        out.write(" NyX0 =  -444.630 , NyY0 =   366.600 , Nyangle =  117.957001\n\n")
        out.write(correction_message(bnmr) + "\n\n")
        out.write("PHOTON ENERGIES (MeV)\n")
        out.write(" NEN   Eglo       Eghi      Eg        width    Overlap\n\n")
        for row in output_rows:
            if row.overlap is None:
                out.write("%4d%10.3f%10.3f%9.3f%9.3f\n" % (
                    row.output_channel, row.eg_low, row.eg_high, row.eg, row.width
                ))
            else:
                out.write("%4d%10.3f%10.3f%9.3f%9.3f%9.3f\n" % (
                    row.output_channel, row.eg_low, row.eg_high, row.eg, row.width, row.overlap
                ))


def write_plot_output(path: str, rows: Iterable[ChannelResult], ebeam_mami: float) -> None:
    output_rows = sorted(rows, key=lambda row: row.output_channel)
    with open(path, "w", encoding="ascii") as out:
        for row in output_rows:
            electron_energy_corrected = ebeam_mami - row.eg
            out.write("%4.0f.%11.3f%11.3f%11.3f%9.3f\n" % (
                float(row.output_channel), electron_energy_corrected, row.eg, row.correction, row.width
            ))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Calculate new-FPD tagger photon energy calibration.")
    parser.add_argument("bnmr", type=float, help="magnet field NMR reading in Tesla")
    parser.add_argument("ebeam", type=float, help="TOTAL MAMI electron beam energy in MeV")
    parser.add_argument("-o", "--output", help="printed calibration output file")
    parser.add_argument("-p", "--plot-output", help="optional compact 3-column output file")
    return parser.parse_args()


def main() -> None:
    signal.signal(signal.SIGPIPE, signal.SIG_DFL)
    args = parse_args()
    rows, meta = calculate(args.bnmr, args.ebeam)
    if args.output:
        write_printed_output(args.output, rows, args.bnmr, args.ebeam, meta)
    if args.plot_output:
        write_plot_output(args.plot_output, rows, args.ebeam)
    if not args.output and not args.plot_output:
        for row in sorted(rows, key=lambda item: item.output_channel):
            overlap = "" if row.overlap is None else f" {row.overlap:8.3f}"
            print(f"{row.output_channel:4d} {row.eg_low:9.3f} {row.eg_high:9.3f} {row.eg:9.3f} {row.width:8.3f}{overlap}")


if __name__ == "__main__":
    main()
