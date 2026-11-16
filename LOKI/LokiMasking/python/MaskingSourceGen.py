import math
import G4CustomPyGen
from Units import units
import Utils.NeutronMath
import G4GeoLoki.LokiAimHelper as LokiAim
import G4Interfaces

class MaskingSourceGen(G4CustomPyGen.GenBase):
    def declare_parameters(self):
        self.addParameterDouble("gen_x_offset_meters", 0.0)
        self.addParameterDouble("gen_y_offset_meters", 0.0)
        self.addParameterDouble("gen_x_width_meters", 0.0)
        self.addParameterDouble("gen_y_width_meters", 0.0)
        #self.addParameterDouble("z_width_meters", 0.001)
        self.addParameterInt("aiming_bank_id", -1, -1, 8)
        self.addParameterInt("aiming_pixel_id_min", -1)
        self.addParameterInt("aiming_straw_pixel_number", 512) #used only for aiming, NOT for analysis
        # particle (default since 2026-11-16: neutrons with gravity): neutrons with the empty physics list (the Launcher
        # default PL_Empty) pass through all materials without interacting, like geantinos, but fall under gravity
        # (Launcher parameter gravity); geantinos (particle_type=geantino gravity=no) fly straight
        self.addParameterString("particle_type", "neutron") #"neutron" or "geantino"
        self.addParameterDouble("neutron_wavelength_aangstrom", 9.5)
        # aim along the parabola of a falling neutron (gravity -y, gravity_g_ms2) so that it reaches the aimed point
        self.addParameterBoolean("gravity_aiming", False)
        self.addParameterDouble("gravity_g_ms2", 9.80665)
        # aimed point of each pixel: its centre, or one of its four corners as seen from the source, aim_edge_margin_mm
        # inside the pixel: corner_<along><across>, e.g. corner_pm = +end of the pixel along the straw, -side of the straw
        # (across = perpendicular to the straw and to the line of sight, i.e. the outline of the gas cylinder of radius
        # aim_straw_radius_mm, the Converter radius = straw outer radius 3.75 mm - wall 0.0254 mm); a pixel is then
        # masked unless all four corners are seen (the lit part of the pixel's outline is convex, so its corners
        # being lit means that the whole outline is lit)
        self.addParameterString("aim_point", "centre")
        self.addParameterDouble("aim_edge_margin_mm", 0.05)
        self.addParameterDouble("aim_straw_radius_mm", 3.7246)

    def init_generator(self,gun):
        assert self.particle_type in ("geantino", "neutron"), "particle_type must be geantino or neutron"
        assert not (self.gravity_aiming and self.particle_type != "neutron"), "gravity needs particle_type=neutron (for geantinos: gravity=no)"
        gun.set_type(self.particle_type)
        if self.particle_type == "neutron":
          gun.set_energy(Utils.NeutronMath.neutronWavelengthToEKin(self.neutron_wavelength_aangstrom * units.angstrom))
          self.speed_ms = 3956.034 / self.neutron_wavelength_aangstrom  # v [m/s] = h / (m lambda)

        # bank placements of the geometry (exposed as geo_bank_calibration by the Launcher; nominal if not exposed)
        bankCalibration = self.geo_bank_calibration if self.hasParameterString("geo_bank_calibration") else LokiAim.NOMINAL_BANK_CALIBRATION
        self.aimHelper = LokiAim.AimHelper(self.geo_rear_detector_distance_m *units.m, self.aiming_straw_pixel_number, 9, bankCalibration)
        self.totalNumberOfPixels = self.aimHelper.getTotalNumberOfPixels()
        loc_aiming_bank_id = self.aiming_bank_id if self.aiming_bank_id >= 0 else 0
        bank_pixel_id_min = self.aimHelper.getBankPixelOffset(loc_aiming_bank_id)
        number_of_pixels_in_bank = self.aimHelper.getNumberOfPixels(loc_aiming_bank_id)

        if(self.aiming_bank_id < 0):
          print(f"Total number of pixels in full geometry: {self.totalNumberOfPixels} (set -n accordingly to cover the whole geometry!)")
        else:
          print(f"Number of pixels in bank{self.aiming_bank_id}: {number_of_pixels_in_bank} (set -n accordingly to cover the whole bank!)")
          print(f"Lowest pixel id in bank{self.aiming_bank_id}: {bank_pixel_id_min}")

        self.id_min_offset = bank_pixel_id_min
        if(self.aiming_pixel_id_min>=0):
          self.id_min_offset = self.aiming_pixel_id_min
          print(f"aiming_pixel_id_min is set to: {self.aiming_pixel_id_min}. This will be used as the first pixel to aim at, overriding the lowest pixel id in the selected/default bank.")
        else:
          print(f"First pixel to aim at: {self.id_min_offset}")
        #bank pixel limits: 0, 401408, 516096, 602112, 716800, 802816, 1003520, 1232896, 1376256, 1605632 (for 256 pixels/straw)
        #                   0, 802816, 1032192, 1204224, 1433600, 1605632, 2007040, 2465792, 2752512, 3211264 (for 512 pixels/straw)
        self.m_nprocs = 0 #number of processes
        assert self.aim_point in ("centre", "corner_pp", "corner_pm", "corner_mp", "corner_mm"), "invalid aim_point"
        self.pixelsInStraw = self.aiming_straw_pixel_number

    def delayed_init(self):
        self.m_nprocs = G4Interfaces.nProcs()
        if(self.m_nprocs==1):
          self._i = 0
        else: #parallel processing
          self._i = G4Interfaces.mpID() #id of the process
          # Each process with mpID E[0,m_nprocs-1] deal with pixels where (id % nProcs == mpID)

    def generate_event(self,gun):
        if(self.m_nprocs == 0): #only the first time
           self.delayed_init()
        # Source position -
        sourcePositionX = self.gen_x_width_meters *(self.rand()-0.5) *units.m + self.gen_x_offset_meters *units.m
        sourcePositionY = self.gen_y_width_meters *(self.rand()-0.5) *units.m + self.gen_y_offset_meters *units.m
        sourcePositionZ = 0.0
        gun.set_position(sourcePositionX, sourcePositionY, sourcePositionZ)

        # Direction - toward the centre of a pixel
        pixelId = ((self._i + self.id_min_offset) % self.totalNumberOfPixels)
        # the aimed pixel id, for the analysis (masking_rule=aimed), as the start time in ns (the time has no effect:
        # no physics, and gravity does not depend on it)
        gun.set_time(pixelId * units.ns)

        pixelCentreX, pixelCentreY, pixelCentreZ = self.aimHelper.getPixelCentreCoordinates(pixelId)
        if self.aim_point != "centre":
          pixelCentreX, pixelCentreY, pixelCentreZ = self.edgePoint(pixelId, (pixelCentreX, pixelCentreY, pixelCentreZ),
                                                                   (sourcePositionX, sourcePositionY, sourcePositionZ))

        dx, dy, dz = pixelCentreX - sourcePositionX, pixelCentreY - sourcePositionY, pixelCentreZ - sourcePositionZ
        if self.gravity_aiming:
          gun.set_direction(*self.gravityAimingDirection(dx, dy, dz))
        else:
          gun.set_direction(dx, dy, dz)
        #gun.set_direction(pixelCentreX - sourcePositionX +3*(2*self.rand()-1), pixelCentreY - sourcePositionY+3*(2*self.rand()-1), pixelCentreZ - sourcePositionZ+3*(2*self.rand()-1))
        self._i += self.m_nprocs

    def edgePoint(self, pixelId, c, src):
        """A corner of the pixel as seen from the source (see aim_point), aim_edge_margin_mm inside it: the straw
        direction and the pixel length from the centre of the neighbouring pixel of the same straw"""
        last = (pixelId % self.pixelsInStraw) == self.pixelsInStraw - 1
        n = self.aimHelper.getPixelCentreCoordinates(pixelId - 1 if last else pixelId + 1)
        ax = [(c[k] - n[k]) if last else (n[k] - c[k]) for k in range(3)]
        plen = math.sqrt(sum(a * a for a in ax))
        ax = [a / plen for a in ax]
        los = [c[k] - src[k] for k in range(3)]
        ac = [ax[1] * los[2] - ax[2] * los[1], ax[2] * los[0] - ax[0] * los[2], ax[0] * los[1] - ax[1] * los[0]]
        acn = math.sqrt(sum(a * a for a in ac))
        ac = [a / acn for a in ac]
        margin = self.aim_edge_margin_mm * units.mm
        s_along = 1.0 if self.aim_point[7] == "p" else -1.0
        s_across = 1.0 if self.aim_point[8] == "p" else -1.0
        d_along = s_along * (0.5 * plen - margin)
        d_across = s_across * (self.aim_straw_radius_mm * units.mm - margin)
        return tuple(c[k] + d_along * ax[k] + d_across * ac[k] for k in range(3))

    def gravityAimingDirection(self, dx, dy, dz):
        """Start direction of a neutron of speed v that reaches the point (dx, dy, dz) [G4 length units] from the
        source under gravity g along -y: with the flight time t, v^2 t^2 = dx^2 + dz^2 + (dy + g t^2 / 2)^2, a
        quadratic in T = t^2 whose smaller root is the direct path; the velocity at the start is
        (dx / t, dy / t + g t / 2, dz / t)."""
        x, y, z = dx / units.m, dy / units.m, dz / units.m
        v, g = self.speed_ms, self.gravity_g_ms2
        b = v * v - g * y
        disc = b * b - g * g * (x * x + y * y + z * z)
        assert disc > 0, "the aimed point cannot be reached at this speed"
        T = (b - math.sqrt(disc)) / (0.5 * g * g)
        t = math.sqrt(T)
        return (x / t, y / t + 0.5 * g * t, z / t)

