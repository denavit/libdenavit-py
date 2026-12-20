from math import pi, sqrt
from libdenavit.section import AciStrainCompatibility, FiberSingle, FiberCirclePatch, FiberSection, Rectangle, FiberQuadPatch, RectangularTube
from libdenavit.section.database import reinforcing_bar_database


class RCFT:
    _Es = None
    _Ec = None
    CORNER_RADIUS_FACTOR = {'coldformed': 0.5, 'weldedbox': 0.0}
    #For coldformed steel where inside corner radius is not given, AISC 360-22 Section B4.1b says b = B - 3t
    #  B - 2*t - 2*ri = B - 3t
    #  ri = 0.5*t
    #WeldedBox has sharp corners, so ri = 0.0

    def __init__(self, H, B, t, Fy, fc, units, ri=None, nbH=0, nbB=0, bar_size=None, Ab=None, db=None, Fylr=None, Dp=None,
                 neglect_local_buckling=False, steel_tube_type=None):
        # Main Parameters
        self.H = H
        self.B = B
        self.t = t
        self.Fy = Fy
        self.fc = fc
        self.units = units

        # Internal radius of tube
        if ri is not None:
            self.ri = ri
        elif steel_tube_type is None:
            self.ri = 0
        else:
            key = steel_tube_type.strip().lower()
            if key not in self.CORNER_RADIUS_FACTOR:
                raise ValueError(f'Unknown steel_tube_type: {steel_tube_type!r}')
            self.ri = self.CORNER_RADIUS_FACTOR[key] * t

        # Reinforcing
        if type(nbH) is not int or type(nbB) is not int:
            raise ValueError('nbH and nbB must be integers')
        if 1 in (nbH, nbB) or (nbH < 0 or nbB < 0):
            raise ValueError('nbH or nbB value is not valid')
        self.nbH = nbH
        self.nbB = nbB
        if bar_size is None:
            self.Ab = Ab
            self.db = db
        else:
            bar_data = reinforcing_bar_database[bar_size]
            self.Ab = bar_data['area']
            self.db = bar_data['diameter']
        self.Fylr = Fylr  # Yield strength of longitudinal reinforcing
        self.Dp = Dp  # Distance from outside surface of steel tube to center of longitudinal reinforcing

        # Options
        self.neglect_local_buckling = neglect_local_buckling
        self.C2 = 0.85

        self._eps_c = None

    @property
    def num_bars(self):
        if self.nbH != 0 and self.nbB != 0:
            return 2 * (self.nbH + self.nbB) - 4
        else:
            return 0

    @property
    def Asr(self):
        if self.num_bars == 0:
            return 0.0
        else:
            return self.num_bars * self.Ab

    @property
    def Es(self):
        if self._Es is not None:
            return self._Es

        if self.units.lower() == 'us':
            return 29000

        if self.units.lower() == 'si':
            return 200000

        raise ValueError(f'Es is not set and default is not implemented for {self.units = }')

    @Es.setter
    def Es(self, x):
        self._Es = x

    @property
    def Ec(self):
        if self._Ec is not None:
            return self._Ec

        if self.units.lower() == 'us':
            return 57 * sqrt(self.fc * 1000)

        if self.units.lower() == 'si':
            return 4700 * sqrt(self.fc)

        raise ValueError(f'Ec is not set and default is not implemented for {self.units = }')

    @Ec.setter
    def Ec(self, x):
        self._Ec = x

    @property
    def eps_c(self):
        #Concrete strain at peak compressive stress
        if self._eps_c is not None:
            return self._eps_c
        if self.units.lower() == 'us':
            return (self.fc * 1000) ** (1 / 4) / 4000
        if self.units.lower() == 'si':
            return (self.fc * 145.038) ** (1 / 4) / 4000
        raise ValueError(f'eps_c is not set and default is not implemented for {self.units}')

    @eps_c.setter
    def eps_c(self, x):
        self._eps_c = x

    @property
    def ro(self):
        if self.ri == 0:
            return 0
        else:
            return self.ri + self.t

    @property
    def h(self):
        return self.H - 2 * (self.t + self.ri)
        
    @property
    def b(self):
        return self.B - 2 * (self.t + self.ri)

    @property
    def Hc(self):
        return self.H - 2 * self.t

    @property
    def Bc(self):
        return self.B - 2 * self.t

    @property
    def As(self):
        return self.Ag - self.Ac - self.Asr

    @property
    def Ac(self):
        return self.Bc * self.Hc - (4 - pi) * self.ri ** 2 - self.Asr

    @property
    def Ag(self):
        return self.B * self.H - (4 - pi) * self.ro ** 2

    def Is(self, axis):
        shp = RectangularTube(self.H, self.B, self.t, self.ro)
        return shp.I(axis)

    def Ic(self, axis):
        shp = Rectangle(self.Hc, self.Bc, self.ri)
        return shp.I(axis) - self.Isr(axis)

    def Isr(self, axis):
        if self.nbH == 0 or self.nbB == 0:
            return 0

        else:
            I = 0
            (x,y) = self.reinforcing_coordinates()
            if axis == 'x':
                for yi in y:
                    I += yi*yi
            elif axis == 'y':
                for xi in x:
                    I += xi*xi
            else:
                raise ValueError(f'Unknown option for axis: {axis}')
            I = I*self.Ab
            return I

    def Ig(self, axis):
        shp = Rectangle(self.H, self.B, self.ro)
        return shp.I(axis)

    def Js(self, axis):
        shp = RectangularTube(self.H, self.B, self.t, self.ro)
        return shp.J(axis)

    def reinforcing_coordinates(self):
        if self.nbH != 0 and self.nbB != 0:
            x = []
            y = []
            for i in range(self.nbH):
                for j in range(self.nbB):
                    if i in [0, self.nbH - 1] or j in [0, self.nbB - 1]:
                        x.append(j * (self.B - 2 * self.Dp) / (self.nbB - 1) - self.B / 2 + self.Dp)
                        y.append(i * (self.H - 2 * self.Dp) / (self.nbH - 1) - self.H / 2 + self.Dp)
            return x, y
        else:
            return 0, 0

    def aci_strain_compatibility_object(self):
        id_steel = 1
        id_conc = 2
        id_reinf = 3
        fs = self.fiber_section_object(id_steel, id_conc, id_reinf)
        scACI = AciStrainCompatibility(fs, "RCFT")
        scACI.add_concrete_boundary(-self.Bc/2 + self.ri, -self.Hc/2 + self.ri, self.ri)
        scACI.add_concrete_boundary(-self.Bc/2 + self.ri, +self.Hc/2 - self.ri, self.ri)
        scACI.add_concrete_boundary(+self.Bc/2 - self.ri, -self.Hc/2 + self.ri, self.ri)
        scACI.add_concrete_boundary(+self.Bc/2 - self.ri, +self.Hc/2 - self.ri, self.ri)

        scACI.add_steel_boundary(-self.B/2 + self.ro, -self.H/2 + self.ro, self.ro)
        scACI.add_steel_boundary(-self.B/2 + self.ro, +self.H/2 - self.ro, self.ro)
        scACI.add_steel_boundary(+self.B/2 - self.ro, -self.H/2 + self.ro, self.ro)
        scACI.add_steel_boundary(+self.B/2 - self.ro, +self.H/2 - self.ro, self.ro)

        scACI.add_material(id_steel, 'steel', self.Fy, self.Es)
        scACI.add_material(id_conc, 'concrete', self.fc, self.units)
        scACI.add_material(id_reinf, 'steel', self.Fylr, self.Es)

        return scACI

    def fiber_section_object(self, id_steel, id_conc, id_reinf, nfx=200, nfy=200):
        fs = FiberSection(nfx, nfy)
        # Steel and Concrete
        if self.ri == 0:
            b1 = self.B/2 - self.t
            b2 = self.B/2
            d1 = self.H/2 - self.t
            d2 = self.H/2

            # Steel Section
            fs.add_fibers(FiberQuadPatch(-b1, d1,-b1, d2, b1, d2, b1, d1, id_steel))
            fs.add_fibers(FiberQuadPatch(-b1,-d2,-b1,-d1, b1,-d1, b1,-d2, id_steel))
            fs.add_fibers(FiberQuadPatch(-b2,-d2,-b2, d2,-b1, d2,-b1,-d2, id_steel))
            fs.add_fibers(FiberQuadPatch( b1,-d2, b1, d2, b2, d2, b2,-d2, id_steel))

            # Concrete Section
            fs.add_fibers(FiberQuadPatch(-b1,-d1,-b1, d1, b1, d1, b1,-d1, id_conc))

        else:
            b1 = self.B / 2 - self.ro
            b2 = self.B / 2 - (self.ro - self.ri)
            b3 = self.B / 2
            d1 = self.H / 2 - self.ro
            d2 = self.H / 2 - (self.ro - self.ri)
            d3 = self.H / 2

            # Steel Section
            fs.add_fibers(FiberQuadPatch(-b1, d2, -b1, d3, b1, d3, b1, d2, id_steel))
            fs.add_fibers(FiberQuadPatch(-b1, -d3, -b1, -d2, b1, -d2, b1, -d3, id_steel))
            fs.add_fibers(FiberQuadPatch(b2, -d1, b2, d1, b3, d1, b3, -d1, id_steel))
            fs.add_fibers(FiberQuadPatch(-b3, -d1, -b3, d1, -b2, d1, -b2, -d1, id_steel))
            fs.add_fibers(FiberCirclePatch(b1, d1, self.ri, self.ro, id_steel, a1=0, a2=pi / 2))
            fs.add_fibers(FiberCirclePatch(-b1, d1, self.ri, self.ro, id_steel, a1=pi / 2, a2=pi))
            fs.add_fibers(FiberCirclePatch(-b1, -d1, self.ri, self.ro, id_steel, a1=pi, a2=3*pi / 2))
            fs.add_fibers(FiberCirclePatch(b1, -d1, self.ri, self.ro, id_steel, a1=3 * pi / 2, a2=2 * pi))

            # Concrete Section
            fs.add_fibers(FiberQuadPatch(-b2, -d1, -b2, d1, b2, d1, b2, -d1, id_conc))
            fs.add_fibers(FiberQuadPatch(-b1, d1, -b1, d2, b1, d2, b1, d1, id_conc))
            fs.add_fibers(FiberQuadPatch(-b1, -d2, -b1, -d1, b1, -d1, b1, -d2, id_conc))
            fs.add_fibers(FiberCirclePatch(b1, d1, 0.0, self.ri, id_conc, a1=0, a2=pi/2))
            fs.add_fibers(FiberCirclePatch(-b1, d1, 0.0, self.ri, id_conc, a1=pi/2, a2=pi))
            fs.add_fibers(FiberCirclePatch(-b1, -d1, 0.0, self.ri, id_conc, a1=pi, a2=3*pi / 2))
            fs.add_fibers(FiberCirclePatch(b1, -d1, 0.0, self.ri, id_conc, a1=3*pi / 2, a2=2*pi))

        # Reinforcement
        if self.nbH > 0:
            x, y = self.reinforcing_coordinates()
            for i in range(self.num_bars):
                fs.add_fibers(FiberSingle(self.Ab, x[i], y[i], id_reinf, id_conc))
        return fs

    def Pp(self):
        # Plastic axial compressive strength        
        return self.Fy*self.As + self.C2*self.fc*(self.Ac + self.Asr*self.Es/self.Ec)

    def Pno(self):
        # Nominal axial compressive strength without consideration of length effects

        # Width-to-thickness ratios
        λ = max(self.b/self.t,self.h/self.t)
        λp = 2.26*sqrt(self.Es/self.Fy)
        λr = 3.00*sqrt(self.Es/self.Fy)
        λmax = 5.00*sqrt(self.Es/self.Fy)
        
        if λ <= λp or self.neglect_local_buckling:
            # Compact Composite
            return self.Pp()
            
        elif λ <= λr:
            # Noncompact Composite
            Pp = self.Pp()
            Py = self.Fy*self.As + 0.7*self.fc*(self.Ac + self.Asr*self.Es/self.Ec)           
            return Pp - (Pp-Py)*(λ-λp)**2/(λr-λp)**2
            
        elif λ <= λmax:
            # Slender Composite
            Fn = 9*self.Es/λ**2
            return Fn*self.As + 0.7*self.fc*(self.Ac + self.Asr*self.Es/self.Ec)
            
        else:
            raise Exception('Width-to-thickness ratio greater than maximum permitted')

    @property
    def C3(self):
        # Coefficient for effective stiffness of filled composite members (AISC I2.2b)
        return min(0.9, 0.45 + 3*(self.As + self.Asr)/self.Ag)

    def EIeff(self, axis='x'):
        # Effective flexural stiffness of the composite section
        return self.Es*self.Is(axis) + self.Es*self.Isr(axis) + self.C3*self.Ec*self.Ic(axis)

    def Pe(self, Lc, axis='x'):
        # Elastic critical buckling load; Lc is the effective length (K*L)
        return pi**2*self.EIeff(axis)/Lc**2

    def Pnc(self, Lcx=0, Lcy=0):
        # Nominal axial compressive strength including length effects.
        # Lcx, Lcy: effective lengths (K*L) for buckling about the x and y axes.
        Pno = self.Pno()
        Pnc = Pno
        for Lc, axis in ((Lcx, 'x'), (Lcy, 'y')):
            if Lc < 0:
                raise ValueError('Effective length cannot be negative')
            if Lc == 0:
                continue
            Pe = self.Pe(Lc, axis)
            if Pno/Pe <= 2.25:
                Pn = Pno*0.658**(Pno/Pe)
            else:
                Pn = 0.877*Pe
            Pnc = min(Pnc, Pn)
        return Pnc

    def Pnt(self):
        # Nominal axial tensile strength
        Pnt = self.Fy*self.As
        if self.Asr > 0:
            Pnt += self.Fylr*self.Asr
        return Pnt

    def Mp_commentary(self):
        ap = (2*self.Fy*self.H*self.t + self.C2*self.fc*self.Bc*self.t)/(4*self.Fy*self.t + self.C2*self.fc*self.Bc)
        Mp = (self.Bc*self.t*self.Fy)*(ap-self.t/2) + \
             (ap*2*self.t*self.Fy)*(1/2*ap) + \
             ((self.H-ap)*2*self.t*self.Fy)*(1/2*(self.H-ap)) + \
             (self.Bc*self.t*self.Fy)*((self.H-ap)-self.t/2) + \
             (self.C2*self.fc*(ap-self.t)*self.Bc)*((ap-self.t)/2)
        return Mp

    def Mn_commentary(self):
        # Nominal axial compressive strength without consideration of length effects

        # Width-to-thickness ratios
        λ = max(self.b/self.t,self.h/self.t)
        λp = 2.26*sqrt(self.Es/self.Fy)
        λr = 3.00*sqrt(self.Es/self.Fy)
        λmax = 5.00*sqrt(self.Es/self.Fy)
        
        if λ <= λp or self.neglect_local_buckling:
            # Compact Composite
            return self.Mp_commentary()
            
        elif λ <= λr:
            # Noncompact Composite
            Mp = self.Mp_commentary()
            ay = (2*self.Fy*self.H*self.t + 0.35*self.fc*self.Bc*self.t)/(4*self.Fy*self.t + 0.35*self.fc*self.Bc)
            My = (self.Bc*self.t*self.Fy)*(ay-self.t/2) + \
                 (ay*self.t*self.Fy)*(2/3*ay) + \
                 (ay*self.t*self.Fy)*(2/3*ay) + \
                 ((self.H-2*ay)*2*self.t*self.Fy)*(ay+(self.H-2*ay)/2) + \
                 (self.Bc*self.t*self.Fy)*((self.H-ay)-self.t/2) + \
                 (0.35*self.fc*(ay-self.t)*self.Bc)*(2/3*(ay-self.t))      
            return Mp - (Mp-My)*(λ-λp)/(λr-λp)
            
        elif λ <= λmax:
            # Slender Composite
            Fn = 9*self.Es/λ**2
            an = (self.Fy*self.H*self.t + (0.35*self.fc+self.Fy-Fn)*self.Bc*self.t)/(self.t*(Fn+self.Fy) + 0.35*self.fc*self.Bc)
            Mn = (self.Bc*self.t*Fn)*(an-self.t/2) + \
                 (an*2*self.t*0.5*Fn)*(2/3*an) + \
                 ((self.H-an)*2*self.t*0.5*self.Fy)*(2/3*(self.H-an)) + \
                 (self.Bc*self.t*self.Fy)*((self.H-an)-self.t/2) + \
                 (0.35*self.fc*(an-self.t)*self.Bc)*(2/3*(an-self.t))      
            return Mn
            
        else:
            raise Exception('Width-to-thickness ratio greater than maximum permitted')

def run_example():
    H = 40
    B = 20
    t = 1
    fy = 60
    fc = 4
    ri = 0

    section = RCFT(H, B, t, fy, fc, 'US', ri, 1, 4, Ab=0.2, Fylr=60, Dp=3)

    fs = section.fiber_section_object(1, 2, 3)
    fs.plot_fibers()
    fs.print_section_properties()

    print(f'As  = {section.As}')
    print(f'Ac  = {section.Ac}')
    print(f'Asr = {section.Asr}')
    
    axis = 'y'
    Is  = section.Is(axis)
    Ic  = section.Ic(axis)
    Isr = section.Isr(axis)
    print(f'Is  = {Is}')
    print(f'Ic  = {Ic}')
    print(f'Isr = {Isr}')

    scACI = section.aci_strain_compatibility_object()


if __name__ == '__main__':
    run_example()

