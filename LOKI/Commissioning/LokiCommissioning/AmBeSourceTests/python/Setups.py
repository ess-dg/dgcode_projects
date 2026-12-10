"""The setups of the LoKI detector tests with the AmBe source as parameters of sb_lokiambe_sim.

Each test is a catalogue in the data of this package, data/<test>.toml (e.g. October2026.toml): a [common] table, the
absorber_strips and absorber_plates items (each with the setups it was in) and the [setups.<name>] tables. The parameters
of a setup: those of [common], then the absorber_strips and absorber_plates of that setup (joined with ';' in the order
of the file), then the parameters of the setup itself (they replace the common ones).
"""
import functools
import glob
import hashlib
import os
import tomllib

PACKAGE = 'AmBeSourceTests'
ABSORBER_PARAMETERS = ('absorber_strips', 'absorber_plates')
SETUP_INFO = ('runs', 'description')  # setup entries that are not simulation parameters


def _data_dir():
    return os.path.join(os.environ['SBLD_DATA_DIR'], PACKAGE)


def tests():
    """The names of the tests (their catalogue files)."""
    return sorted(os.path.basename(p)[:-len('.toml')] for p in glob.glob(os.path.join(_data_dir(), '*.toml')))


def catalogue_path(test):
    if test not in tests():
        raise ValueError(f'unknown test {test!r} (tests: {", ".join(tests())})')
    return os.path.join(_data_dir(), f'{test}.toml')


@functools.cache
def load(test):
    """The catalogue of a test (checked)."""
    with open(catalogue_path(test), 'rb') as f:
        catalogue = tomllib.load(f)
    setups = catalogue.get('setups', {})
    if not setups:
        raise ValueError(f'{test}.toml: no setups')
    for parameter in ABSORBER_PARAMETERS:
        for item in catalogue.get(parameter, []):
            if 'value' not in item or 'setups' not in item or set(item['setups']) - set(setups):
                raise ValueError(f'{test}.toml: {parameter} item {item.get("name")!r}: no value, or wrong setups')
    return catalogue


def checksum(test):
    """The first 12 hex digits of the SHA-256 of the catalogue file (recorded with the simulation)."""
    with open(catalogue_path(test), 'rb') as f:
        return hashlib.sha256(f.read()).hexdigest()[:12]


def names(test):
    return list(load(test)['setups'])


def parameters(test, name):
    """{parameter: value} (strings) of a setup of a test, in the order of the catalogue."""
    catalogue = load(test)
    if name not in catalogue['setups']:
        raise ValueError(f'unknown setup {name!r} of {test} (setups: {", ".join(catalogue["setups"])})')
    out = {key: str(value) for key, value in catalogue.get('common', {}).items()}
    for parameter in ABSORBER_PARAMETERS:
        items = [item['value'] for item in catalogue.get(parameter, []) if name in item['setups']]
        if items:
            out[parameter] = ';'.join(items)
    out.update({key: str(value) for key, value in catalogue['setups'][name].items() if key not in SETUP_INFO})
    return out


def expand(args):
    """(test or None, setup or None, args): test=TEST setup=NAME in the command line arguments replaced by the
    parameters of the setup (key=value); a parameter given on the command line replaces the one of the setup."""
    def given(key):
        values = [a[len(key) + 1:] for a in args if a.startswith(key + '=')]
        if len(values) > 1:
            raise ValueError(f'{key}= given more than once')
        return values[0] if values else None
    test, name = given('test'), given('setup')
    if test is None and name is None:
        return None, None, list(args)
    if test is None or name is None:
        raise ValueError(f'give both test= and setup= (tests: {", ".join(tests())})')
    rest = [a for a in args if not a.startswith(('test=', 'setup='))]
    on_command_line = {a.split('=', 1)[0] for a in rest if '=' in a and not a.startswith('-')}
    expanded = [f'{key}={value}' for key, value in parameters(test, name).items() if key not in on_command_line]
    return test, name, expanded + rest
