"""Gaussian calculation metadata, including functional / electronic-structure method."""
import re
import numpy as np
import streamlit as st

# Route keywords that are job controls rather than electronic structure methods.
CONTROL = {'opt','freq','irc','sp','scan','stable','guess','geom','pop','scrf','int',
           'scf','nosymm','symmetry','pseudo','empiricaldispersion','density',
           'output','iop','test','force','polar','nmr','td','volume','counterpoise',
           'temperature','pressure','units','external','chkbas','gen','genecp',
           'maxdisk','pbc','oniom','readfc','restart','modredundant'}


def _routes(text):
    """Extract all Gaussian route cards, including Link1 and wrapped routes.

    Reject numerical output headings beginning with '#'.
    """
    lines = text.splitlines()
    routes = []
    for i, line in enumerate(lines):
        m = re.match(r'^\s*#\s*(?:[pPnNtT]\s+)?(.*)$', line)
        if not m:
            continue
        first = m.group(1).strip()
        if not re.search(r'(?i)(?:[A-Za-z0-9+*()_-]+/[A-Za-z0-9+*()_-]+|\b(?:irc|opt|freq|sp|nmr|stable|td|scan|force|polar)\b)', first):
            continue
        parts = [first]
        for following in lines[i + 1:]:
            if not following.strip() or following.strip().startswith('-----'):
                break
            parts.append(following.strip())
        routes.append(' '.join(' '.join(parts).split()))
    return routes


def _route(text):
    routes = _routes(text)
    return routes[0] if routes else ''


def method_from_route(text):
    route = _route(text)
    if not route:
        return None
    # Functional/method normally appears as METHOD/BASIS, e.g. wb97xd/def2tzvp.
    for token in re.split(r'\s+', route):
        candidate = token.split('=', 1)[0].strip('(),')
        if '/' in candidate:
            method = candidate.split('/', 1)[0]
            if method and method.lower() not in CONTROL and not method.lower().startswith(('iop(', 'scrf(')):
                return method.upper() if method.lower() in ('pm3','pm6','pm7','am1','hf','mp2','mp3','mp4','gfn2-xtb') else method
    # Semiempirical methods often have no basis, e.g. # opt PM6.
    standalone = {'am1','pm3','pm6','pm7','pddg','mndo','mndo3','mndod','rm1','cnindos','zindo',
                  'hf','rhf','uhf','rohf','mp2','ump2','ccsd','ccsd(t)','b3lyp','pbe0',
                  'm062x','m06-2x','wb97xd','b97d','b97d3','pbe','bp86','blyp','tpss'}
    for token in re.split(r'\s+', route):
        candidate = token.split('=',1)[0].strip('(),').lower()
        if candidate in standalone:
            return candidate.upper() if candidate in {'am1','pm3','pm6','pm7','mndo','rm1','hf','mp2'} else candidate
    return None


def get_method(data, log_file=None):
    # cclib's methods is a list of broad categories (e.g. DFT), not the
    # specific functional. Use metadata first when specific, then Gaussian route.
    metadata = getattr(data, 'metadata', {}) or {}
    for key in ('functional', 'method', 'method_name'):
        value = metadata.get(key)
        if isinstance(value, str) and value.strip() and value.lower() not in ('dft','unknown','not parsed'):
            return value.strip()
    if log_file is not None:
        try:
            text = log_file.getvalue().decode('utf-8', errors='replace')
            found = method_from_route(text)
            if found:
                return found
        except (AttributeError, UnicodeError):
            pass
    methods = getattr(data, 'methods', None)
    if isinstance(methods, (list, tuple)) and methods:
        return ', '.join(map(str, methods)) + ' (general method only)'
    return 'Not parsed'


def calculation_type_from_route(text):
    """Classify the complete Gaussian log, not just its final Link1 route."""
    routes = _routes(text)
    if not routes:
        return 'Not parsed'

    def has(route, keyword):
        # Exclude occurrences inside other keywords or method names.
        return re.search(r'(?i)(?<![\w])' + re.escape(keyword) + r'(?=\s*(?:[=(,\s]|$))', route) is not None

    opt = any(has(r, 'opt') for r in routes)
    freq = any(has(r, 'freq') for r in routes)
    scan = any(has(r, 'scan') or (has(r, 'opt') and has(r, 'modredundant')) for r in routes)
    types = []
    if opt and freq:
        types.append('Optimisation and frequency')
    elif opt:
        types.append('Optimisation')
    elif freq:
        types.append('Frequency')
    for keyword, label in [('irc', 'IRC'), ('stable', 'Stability'), ('nmr', 'NMR')]:
        if any(has(r, keyword) for r in routes):
            types.append(label)
    if scan:
        types.append('Scan')
    return ', '.join(types) if types else 'Single-point / other'


def get_calculation_type(log_file):
    if log_file is None:
        return 'Not parsed'
    try:
        return calculation_type_from_route(log_file.getvalue().decode('utf-8', errors='replace'))
    except (AttributeError, UnicodeError):
        return 'Not parsed'


def render(data, log_file=None):
    if data is None:
        st.info('Gaussian properties unavailable; route information is shown where possible.')
    info = {
        'Method': get_method(data, log_file) if data is not None else (method_from_route(log_file.getvalue().decode('utf-8', errors='replace')) or 'Not parsed' if log_file else 'Not parsed'),
        'Calculation type': get_calculation_type(log_file),
        'Basis': str((getattr(data, 'metadata', {}) or {}).get('basis_set', 'Not parsed')),
        'Charge': str(getattr(data, 'charge', 'Not parsed')),
        'Multiplicity': str(getattr(data, 'mult', 'Not parsed')),
        'Optimization status': str(getattr(data, 'optdone', 'Not parsed')),
    }
    for k, v in info.items():
        st.write(f'**{k}:** {v}')
    if data is None:
        return
    if hasattr(data, 'moenergies'):
        import pandas as pd
        for s, levels in enumerate(data.moenergies):
            st.subheader(f'MO energies: spin channel {s+1}')
            homo = int(data.homos[s]) if hasattr(data, 'homos') and s < len(data.homos) else -1
            st.dataframe(pd.DataFrame({'MO': np.arange(1,len(levels)+1), 'Energy (eV)': levels,
                'Occupancy label': ['HOMO' if i==homo else 'LUMO' if i==homo+1 else '' for i in range(len(levels))]}),
                use_container_width=True, hide_index=True)
    if hasattr(data, 'freeenergy'):
        st.write(f'**Gibbs free energy:** {data.freeenergy:.9f} Eh')
    if hasattr(data, 'enthalpy'):
        st.write(f'**Enthalpy:** {data.enthalpy:.9f} Eh')