"""Plane incidence on one end of w^M=z^M-R^M, k=1.

Run with OPENBLAS_NUM_THREADS=1 python scratchpad/branched_plane_wave_native_contour.py
The piecewise-linear trace spaces at r=R use N elements between marked vertices.
"""
import argparse

import numpy as np
from scipy.linalg import circulant, solve
from scipy.optimize import brentq, minimize_scalar
from scipy.special import hankel1, jv, jvp


def radial_symbols(radius, count):
    """Fourier symbols of the regular and outgoing radial derivative at radius."""
    down = np.zeros(count + 32)
    for m in range(len(down) - 2, -1, -1):
        down[m] = radius / (2 * (m + 1) - radius * down[m + 1])
    inner = np.arange(count + 1) / radius - down[:count + 1]

    up = np.empty(count + 1, complex)
    up[0] = -hankel1(1, radius) / hankel1(0, radius)
    up[1] = hankel1(0, radius) / hankel1(1, radius)
    for m in range(2, count + 1):
        up[m] = 1 / (2 * (m - 1) / radius - up[m - 1])
    return inner, up - np.arange(count + 1) / radius


class Cover:
    def __init__(self, radius, sheets, intervals, angle=.19, aliases=48):
        self.radius, self.sheets, self.angle = radius, sheets, angle
        nodes = sheets * intervals
        self.theta = 2 * np.pi * np.arange(nodes) / nodes
        p = np.arange(nodes)
        sector, vertex = p // intervals, p % intervals
        phase = np.exp(2j * np.pi * sector / sheets)
        nv = 1 + sheets * (intervals - 1)

        def ids(sheet):
            return np.where(vertex == 0, 0, sheet * (intervals - 1) + vertex)

        def condense(matrix, indices):
            reduced = np.zeros((nv, nv), complex)
            entries = phase.conj()[:, None] * matrix * phase[None, :]
            np.add.at(reduced, (indices[:, None], indices[None, :]), entries)
            return reduced

        index = np.arange(-aliases * nodes, aliases * nodes + 1)
        inner, outer = radial_symbols(radius, aliases * nodes)

        def galerkin(symbol):
            Fourier = np.zeros(nodes, complex)
            np.add.at(Fourier, index % nodes, symbol[abs(index)] * np.sinc(index / nodes)**4)
            return circulant(np.fft.ifft(Fourier))

        interior = galerkin(inner)
        outer_indices = ids(sector)
        system = -sheets * condense(galerkin(outer), outer_indices)
        for sheet in range(sheets):
            system += condense(interior, ids(sheet))

        modes = np.arange(-int(2 * radius + 40), int(2 * radius + 40) + 1)
        incidence = 1j**abs(modes) * np.exp(-1j * modes * angle)
        source = -2j * incidence / (np.pi * radius * hankel1(abs(modes), radius))
        load = np.exp(1j * np.outer(self.theta, modes)) @ (np.sinc(modes / nodes)**2 * source)
        rhs = np.zeros(nv, complex)
        np.add.at(rhs, outer_indices, sheets * phase.conj() * load)
        amplitudes = solve(system, rhs)
        self.inner_charts = [phase * amplitudes[ids(i)] for i in range(sheets)]
        self.inner = self.inner_charts[0]
        self.outer = phase * amplitudes[outer_indices]

    def coefficients(self, exterior, modes, sheet=0):
        trace = self.outer if exterior else self.inner_charts[sheet]
        nodes = len(trace)
        return np.fft.fft(trace)[modes % nodes] * np.sinc(modes / nodes)**2 / nodes

    def evaluator(self, exterior, limit, sheet=0):
        radius = self.radius
        modes = np.arange(-limit, limit + 1)
        if not exterior:
            modes = modes[(modes - 1) % self.sheets == 0]
        orders = abs(modes)
        values = self.coefficients(exterior, modes, sheet)
        if exterior:
            native = 1j**orders * jv(orders, radius) * np.exp(-1j * modes * self.angle)
            weights = (values - native) / hankel1(orders, radius)
        else:
            weights = values / jv(orders, radius)

        def field(r, theta, derivative=False):
            r, theta = np.broadcast_arrays(r, theta)
            if exterior:
                radial = hankel1(orders, r[..., None])
                result = np.exp(1j * r * np.cos(theta - self.angle))
            else:
                radial = jvp(orders, r[..., None]) if derivative else jv(orders, r[..., None])
                result = 0
            return result + np.sum(weights * radial * np.exp(1j * theta[..., None] * modes), axis=-1)

        return field

    def central(self):
        f = self.evaluator(False, 70)
        theta = (np.arange(80) + .37) * 2 * np.pi / (80 * self.sheets)
        scale = np.sqrt(np.mean(abs(f(1.84, theta))**2))
        r = np.linspace(3., 4.7, 50)
        best = np.argmin(abs(f(r[:, None], theta[None, :])), axis=0)
        positions = []
        for i, th in zip(best, theta):
            bounds = (r[max(0, i - 1)], r[min(len(r) - 1, i + 1)])
            x = minimize_scalar(lambda v: abs(f(v, th))**2, method='bounded', bounds=bounds).x
            for _ in range(4):
                value, slope = f(x, th), f(x, th, derivative=True)
                x = np.clip(x - np.real(slope.conjugate() * value) / abs(slope)**2, *bounds)
            positions.append(x)
        defect = abs(f(np.array(positions), theta)) / scale
        return scale, np.sqrt(np.mean(defect**2)), max(defect), min(positions), max(positions)

    def contour(self, width, halfangle, limit=135, samples=800, center_offset=0.,
                radial_scallop=0., radial_skew=0., local=False, sector_data=False):
        """Physical contour with a movable cut; the radial shift vanishes at all markers."""
        mu = np.pi + np.pi / self.sheets + center_offset
        if not (np.pi - np.pi / self.sheets + abs(center_offset) < halfangle < np.pi):
            raise ValueError("The angular span must enclose every marker and leave a corridor")
        if width <= 0 or width+np.max(abs(np.asarray(radial_scallop)))+np.max(abs(np.asarray(radial_skew))) >= self.radius-4.7:
            raise ValueError("The central test band must stay outside the obstacle")
        tau = (np.arange(samples) + .5) * 2 * np.pi / samples
        theta = mu + halfangle * np.cos(tau)
        theta_rate = -halfangle*np.sin(tau)
        mtheta = self.sheets*theta
        sector = np.floor(theta*self.sheets/(2*np.pi)).astype(int) % self.sheets
        base = (1-np.cos(mtheta))/2
        if local:
            # Each basis and its first two derivatives vanish at a marker.
            a = np.broadcast_to(radial_scallop,(self.sheets,))[sector]
            b = np.broadcast_to(radial_skew,(self.sheets,))[sector]
            shift = a*base**2+b*base*np.sin(mtheta)
            shift_rate = self.sheets*(a*base*np.sin(mtheta) + b*(base*np.cos(mtheta)+np.sin(mtheta)**2/2))
        else:
            shift = radial_scallop*base + radial_skew*np.sin(mtheta)
            shift_rate = self.sheets*(radial_scallop*np.sin(mtheta)/2 + radial_skew*np.cos(mtheta))
        r = self.radius + shift + width*np.sin(tau)
        ds = np.hypot(width*np.cos(tau)+shift_rate*theta_rate,r*theta_rate)
        exterior = self.evaluator(True, limit)
        values = np.empty(samples,complex)
        parts, masses = [], []
        for outer_face in (False,True):
            face = np.sin(tau)>0 if outer_face else np.sin(tau)<0
            # Continue the outer face inward from end zero, and the inner
            # face outward from central chart zero. They meet across sector zero.
            mask = face & (r>=self.radius)
            end = np.zeros(np.count_nonzero(mask),int) if outer_face else (-sector[mask])%self.sheets
            rotation = 2*np.pi*end/self.sheets
            values[mask] = np.exp(-1j*rotation)*exterior(r[mask],theta[mask]+rotation)
            mask = face & (r<self.radius)
            charts = sector if outer_face else np.zeros(samples,int)
            for sheet in np.unique(charts[mask]):
                take = mask & (charts==sheet)
                values[take] = self.evaluator(False,limit,sheet)(r[take],theta[take])
            parts.append(np.sum(ds[face]*abs(values[face])**2))
            masses.append(np.sum(ds[face]))
        if sector_data:
            return np.bincount(sector,weights=ds*abs(values)**2,minlength=self.sheets), np.bincount(sector,weights=ds,minlength=self.sheets)
        rms = np.sqrt(np.asarray(parts) / masses)
        return rms[0], rms[1], np.sqrt(sum(parts) / sum(masses))

    def fit_local_cut(self, width=.05):
        halfangle = np.pi-np.pi/(2*self.sheets)
        best = np.full(self.sheets,np.inf)
        a = np.zeros(self.sheets)
        b = np.zeros(self.sheets)
        for trial_a in (-.5,-.35,-.25,-.15,-.10,-.05,0.,.05,.1,.2):
            for trial_b in (-.2,-.1,-.05,0.,.05,.1,.2):
                score,length = self.contour(width,halfangle,limit=100,samples=1000,
                    radial_scallop=trial_a,radial_skew=trial_b,local=True,sector_data=True)
                improve = score/length < best
                best[improve] = (score/length)[improve]
                a[improve],b[improve] = trial_a,trial_b
        return a,b

    def cone_jet(self, local_radius=.8, limit=135, samples=160):
        # The unwrapped polar angle around the marker R has period 2*pi*M.
        phi = 2*np.pi*(np.arange(samples)+.37)/samples
        z = self.radius + local_radius*np.exp(1j*phi)
        r, theta = abs(z), np.angle(z)
        ext = r >= self.radius
        exterior = self.evaluator(True, limit)
        phases, traces = [], []
        for sheet in range(self.sheets):
            inside = self.evaluator(False, limit, sheet=sheet)
            u = np.zeros(samples, complex)
            u[~ext] = inside(r[~ext], theta[~ext])
            # The upper crossing is in sector zero, the lower in sector M-1.
            end = (sheet + (phi[ext] > np.pi)) % self.sheets
            shift = 2*np.pi*end/self.sheets
            u[ext] = np.exp(-1j*shift)*exterior(r[ext],theta[ext]+shift)
            traces.extend(u)
            phases.extend((phi+2*np.pi*sheet)/self.sheets)
        traces, phases = np.array(traces), np.array(phases)
        return [np.mean(traces*np.exp(-1j*q*phases))/jv(abs(q)/self.sheets,local_radius)
                for q in (-1,0,1)]

    def marker(self):
        angles = np.arange(self.sheets)*2*np.pi/self.sheets
        return np.mean(np.exp(-1j*angles+1j*self.radius*np.cos(angles-self.angle)))

    def rays(self, limit=135, endpoint=250, spacing=.08, clearance=.3):
        """Sample every physically exterior ray from a marked point, then refine its minima."""
        modes = np.arange(-limit, limit + 1)
        orders = abs(modes)
        dat = self.coefficients(True, modes)
        plane = 1j**orders * jv(orders, self.radius) * np.exp(-1j * modes * self.angle)
        weights = (dat - plane) / hankel1(orders, self.radius)
        ts = 2 * np.pi * np.arange(self.sheets) / self.sheets
        ang = np.exp(1j * np.outer(modes, ts))
        start = self.radius + clearance
        radii = np.linspace(start, endpoint, int((endpoint - start) / spacing) + 1)
        values = (hankel1(orders, radii[:, None]) * weights) @ ang
        values += np.exp(1j * np.outer(radii, np.cos(ts - self.angle)))
        grid = abs(values)
        outcomes = []
        for j, th in enumerate(ts):
            best = min(grid[0, j], grid[-1, j])
            minima = np.flatnonzero((grid[1:-1, j] <= grid[2:, j]) &
                                     (grid[1:-1, j] <= grid[:-2, j])) + 1
            def objective(r):
                return abs(np.exp(1j * r * np.cos(th - self.angle)) +
                           (hankel1(orders, r) * weights) @ ang[:, j])
            for i in minima[grid[minima, j] <= best + .1]:
                best = min(best, minimize_scalar(objective, bounds=(radii[i-1], radii[i+1]),
                                                 method='bounded').fun)
            outcomes.append(best)
        tail_bound = np.sum(abs(weights * hankel1(orders, endpoint)))
        return np.array(outcomes), tail_bound


def tuned_radius(sheets, target=7.015586669815619):
    angles = np.arange(sheets)*2*np.pi/sheets
    def marker(r):
        return np.mean(np.exp(-1j*angles+1j*r*np.sin(angles))).real
    grid = np.linspace(target-1.5,target+1.5,161)
    roots = [brentq(marker,a,b,xtol=2e-14) for a,b in zip(grid,grid[1:]) if marker(a)*marker(b)<0]
    return min(roots,key=lambda x:abs(x-target))

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sheets', type=int, nargs='+', default=[3, 7, 11, 15, 19])
    parser.add_argument('--elements', type=int, nargs='+', default=[12, 24, 48])
    parser.add_argument('--radius', type=float, default=8.)
    parser.add_argument('--native', action='store_true')
    parser.add_argument('--tune-markers', action='store_true')
    parser.add_argument('--fit-local-cut', action='store_true')
    parser.add_argument('--scallop', type=float, default=0.)
    parser.add_argument('--skew', type=float, default=0.)
    args = parser.parse_args()
    for sheets in args.sheets:
        for elements in args.elements:
            radius = tuned_radius(sheets) if args.tune_markers else args.radius
            angle = np.pi/2 if args.tune_markers else .19
            cover = Cover(radius, sheets, elements, angle=angle)
            print('central', sheets, elements, *cover.central(), flush=True)
            if args.fit_local_cut:
                a,b=cover.fit_local_cut()
                halfangle=np.pi-np.pi/(2*sheets)
                print('deformed C2 cut',sheets,elements,*cover.contour(.05,halfangle,limit=145,samples=2400,radial_scallop=a,radial_skew=b,local=True),flush=True)
            if args.native:
                halfangle = np.pi - np.pi / (2*sheets)
                print('marker', radius, abs(cover.marker()), abs(cover.marker()-cover.outer[0]), flush=True)
                print('cone coefficients (-1,0,+1)', *map(abs, cover.cone_jet()), flush=True)
                for width in (.05, .25, .6, 1.1, min(2.2,radius-4.71)):
                    print('contour', sheets, elements, width, *cover.contour(width,halfangle,radial_scallop=args.scallop,radial_skew=args.skew), flush=True)
                values, tail = cover.rays()
                best = int(np.argmax(values))
                print('ray from R+0.3', sheets, elements, best, values[best], 'finite-mode tail bound', tail, flush=True)
