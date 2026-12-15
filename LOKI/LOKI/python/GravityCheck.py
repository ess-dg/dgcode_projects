"""Check that the framework lets gravity act on neutrons.

G4GravityHelper installs a gravity field, but neutrons only follow it since simple-build-dgcode 2.3.0
(mctools/simplebuild-dgcode#68, #69: G4Transportation::EnableGravity, the g argument, and a step limiter that works
with NCrystal). With older versions the neutrons fly straight without any warning, so the LOKI launchers stop instead.
"""

def require_neutron_gravity():
    from G4GravityHelper import hooks
    if not hasattr(hooks.NeutronGravity, 'setStrength'): #added in 2.3.0, with the fix
        raise SystemExit('ERROR: gravity=yes needs simple-build-dgcode >= 2.3.0 (older versions do not let gravity act '
                         'on neutrons); update the environment or use gravity=no')
