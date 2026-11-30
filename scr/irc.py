"""Single-file Gaussian IRC visualisation, regardless of IRC direction."""
import re
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from .gaussian_io import parse_log, xyz_frame
from .viewer import viewer

HARTREE_TO_KCAL = 627.509474
NUM = r'[-+]?\d+(?:\.\d*)?(?:[EeDd][-+]?\d+)?'


def parse_irc(raw):
    text = raw.decode('utf-8', errors='replace')
    if 'O   R   C   A' in text[:3000]:
        raise ValueError('This is an ORCA output, not a Gaussian IRC output.')
    if not re.search(r'\bIRC\b|reaction path|intrinsic reaction coordinate', text, re.I):
        raise ValueError('This file does not appear to contain an IRC calculation.')
    data = parse_log(raw)
    numbers = np.asarray(getattr(data, 'atomnos', []), dtype=int)
    coords = np.asarray(getattr(data, 'atomcoords', []), dtype=float)
    if coords.ndim != 3 or not len(coords) or not len(numbers):
        raise ValueError('No molecular geometries could be extracted from this output.')
    # Gaussian reaction-path summary contains energy (Eh) and path coordinate.
    # Extract only explicit summary rows, never arbitrary SCF iterations.
    summaries = re.findall(
        r'Summary of reaction path following(.*?)(?=Summary of reaction path following|Normal termination|Job cpu time|Leave Link|\Z)',
        text, flags=re.I | re.S)
    records = []
    for block in summaries:
        for line in block.splitlines():
            m = re.fullmatch(r'\s*('+NUM+r')\s+('+NUM+r')\s*', line, re.I)
            if m:
                energy = float(m.group(1).replace('D','E'))
                coordinate = float(m.group(2).replace('D','E'))
                if -100000 < energy < 10000:
                    records.append((coordinate, energy))
    scf = np.asarray(getattr(data, "scfenergies", []), dtype=float)
    return numbers, coords, records, scf



def _branch_order(energies, coordinates=None):
    """Reorder TS->endpoint, TS->endpoint as endpoint->TS->endpoint.

    A branch reset must show a substantial upward energy jump; ordinary
    fluctuations during an IRC must not trigger a split. The first branch is
    reversed and the second is retained. The TS is not artificially duplicated.
    """
    e = np.asarray(energies, dtype=float)
    identity = np.arange(len(e), dtype=int)
    if len(e) < 6 or not np.all(np.isfinite(e)):
        return identity, None
    differences = np.diff(e)
    span = float(np.ptp(e))
    if span <= 0:
        return identity, None
    candidates = np.where(differences > 0.35 * span)[0]
    if len(candidates) != 1:
        return identity, None
    boundary = int(candidates[0] + 1)
    if boundary < 3 or len(e) - boundary < 3:
        return identity, None
    # Both branches must start near the high-energy TS region.
    if not (e[0] > e[boundary-1] and e[boundary] > e[-1]):
        return identity, None
    return np.r_[np.arange(boundary-1, -1, -1),
                 np.arange(boundary, len(e))], boundary


def _reordered_profile(energies, coordinates=None):
    """Return ordered indices and an appropriate continuous plotting axis."""
    order, boundary = _branch_order(energies)
    if coordinates is not None and len(coordinates) == len(energies):
        x = np.asarray(coordinates, dtype=float)[order]
        if boundary is not None and not np.all(np.diff(x) > 0):
            # Gaussian may use separate positive coordinates for both branches.
            x = np.arange(len(order), dtype=float)
    else:
        x = np.arange(len(order), dtype=float)
    return order, x, boundary


def render(style, bg, spin):
    st.subheader('Intrinsic reaction coordinate (IRC)')
    st.caption('Upload one Gaussian IRC output (.log/.out): forward, reverse, or both directions. No direction selection is required.')
    uploaded = st.file_uploader('Gaussian IRC output', type=['log','out'], key='irc_single_output')
    if uploaded is None:
        st.info('Choose a Gaussian IRC output file to visualise the saved reaction path.')
        return
    try:
        numbers, coords, summary, scf = parse_irc(uploaded.getvalue())
    except Exception as exc:
        st.error(f'Could not read IRC output: {exc}')
        return
    # Apply exactly the same ordering to energies and geometries only when
    # there is an explicit one-to-one correspondence. Otherwise do not guess.
    matched_summary = len(summary) == len(coords)
    matched_scf = len(scf) == len(coords) and np.isfinite(scf).all()
    if matched_summary:
        profile_energy = np.asarray([row[1] for row in summary], float)
        order, _, boundary = _reordered_profile(profile_energy)
        if boundary is not None:
            coords = coords[order]
            summary = [summary[i] for i in order]
            if matched_scf:
                scf = scf[order]
    elif matched_scf:
        order, _, boundary = _reordered_profile(scf)
        if boundary is not None:
            coords = coords[order]
            scf = scf[order]
    else:
        # SCF history can include many iterations per IRC geometry. Reorder
        # the graph only; do not pretend those entries map to animation frames.
        order, _, boundary = _reordered_profile(scf)
        if boundary is not None:
            scf = scf[order]
    n = len(coords)
    identity = (uploaded.name, hash(uploaded.getvalue()))
    if st.session_state.get('irc_single_identity') != identity:
        st.session_state['irc_single_identity'] = identity
        st.session_state['irc_single_step'] = 1
        st.session_state['irc_single_last_clicked'] = None
    if 'irc_single_pending' in st.session_state:
        st.session_state['irc_single_step'] = st.session_state.pop('irc_single_pending')
    st.metric('Saved geometries', n)
    left, right = st.columns([3,2])
    with right:
        step = st.slider('Reaction-path geometry', 1, n, key='irc_single_step')
        animate = st.toggle('Animate reaction path', value=False, disabled=n < 2, key='irc_single_animate')
        matched = len(summary) == n
        if matched:
            x = np.array([p[0] for p in summary], float)
            if not np.all(np.diff(x) > 0):
                x = np.arange(1, n + 1, dtype=float)
            energy = np.array([p[1] for p in summary], float)
            relative = (energy-energy.max()) * HARTREE_TO_KCAL
            fig = go.Figure(go.Scatter(x=x, y=relative, mode='lines+markers',
                marker=dict(size=8), customdata=np.arange(1,n+1), name='IRC'))
            fig.update_layout(height=340, xaxis_title='Reaction coordinate (Gaussian units)',
                yaxis_title='Energy relative to maximum (kcal/mol)',
                clickmode='event+select', margin=dict(l=20,r=20,t=20,b=20))
            selection = st.plotly_chart(fig, key='irc_single_profile', on_select='rerun',
                selection_mode='points', use_container_width=True)
            if selection.selection.points:
                clicked = int(selection.selection.points[-1]['customdata'])
                if clicked != st.session_state['irc_single_last_clicked']:
                    st.session_state['irc_single_last_clicked'] = clicked
                    st.session_state['irc_single_pending'] = clicked
                    st.rerun()
            st.metric('Relative energy', f'{relative[step-1]:.2f} kcal/mol')
            st.caption('Click a profile point to display its corresponding geometry.')
        else:
            # The IRC summary is often missing or its point count differs from
            # cclib's saved geometry count. Still show the actual SCF history,
            # as in the Visualisation tab, without implying a false mapping.
            finite = np.isfinite(scf)
            if finite.any():
                energy_eh = scf / 27.211386245988
                values = energy_eh[finite]
                ymin, ymax = float(values.min()), float(values.max())
                pad = max((ymax - ymin) * 0.05, 1e-6)
                fig = go.Figure(go.Scatter(
                    x=np.arange(1, len(energy_eh) + 1), y=energy_eh,
                    mode='lines+markers', name='SCF energy',
                    line=dict(color='#38bdf8', width=2), marker=dict(size=5)))
                fig.update_layout(height=340, xaxis_title='SCF energy entry',
                    yaxis_title='Electronic energy (Eh)', yaxis_range=[ymin-pad, ymax+pad],
                    margin=dict(l=20,r=20,t=20,b=20), showlegend=False)
                aligned = len(energy_eh) == n and bool(finite.all())
                if aligned:
                    fig.update_layout(clickmode='event+select')
                    selection = st.plotly_chart(fig, key='irc_scf_history',
                        on_select='rerun', selection_mode='points', use_container_width=True)
                    if selection.selection.points:
                        clicked = int(selection.selection.points[-1]['point_index']) + 1
                        if clicked != st.session_state.get('irc_single_last_clicked'):
                            st.session_state['irc_single_last_clicked'] = clicked
                            st.session_state['irc_single_pending'] = clicked
                            st.rerun()
                    st.caption('SCF entries and saved geometries have equal counts. Click a point to select the corresponding geometry; verify the alignment for your Gaussian job.')
                else:
                    st.plotly_chart(fig, use_container_width=True)
                    st.caption('SCF energy history is displayed, but SCF entries cannot be reliably matched to IRC geometries. Point-to-geometry selection is disabled.')
            else:
                st.warning('No IRC summary profile or SCF energy history could be extracted from this output.')
        current = xyz_frame(numbers, coords[step-1], f'IRC step {step}')
        st.download_button('Download selected XYZ', current, file_name=f'irc_{step}.xyz')
        frames = [xyz_frame(numbers, c, f'IRC step {i+1}') for i,c in enumerate(coords)]
        st.download_button('Download full XYZ trajectory', ''.join(frames), file_name='irc_trajectory.xyz')
    with left:
        if animate:
            viewer(frames=frames, style=style, bg=bg, spin=spin, animate=True)
        else:
            viewer(xyz=current, style=style, bg=bg, spin=spin)
    #with st.expander('Reaction-path data'):
    #    table = pd.DataFrame({'Step':np.arange(1,n+1)})
    #    if matched:
    #        table['Reaction coordinate'] = x
    #        table['Energy (Eh)'] = energy
    #        table['Relative energy (kcal/mol)'] = relative
    #    st.dataframe(table, hide_index=True, use_container_width=True)
    if boundary is not None and (matched_summary or matched_scf):
        st.caption('Two IRC branches detected and reordered consistently for the profile and geometry animation (endpoint to TS to endpoint).')
    elif boundary is not None:
        st.warning('The SCF profile has been reordered, but SCF entries do not correspond one-to-one with saved geometries. Animation remains in the original geometry order to avoid incorrect frame mapping.')
    else:
        st.caption('No unambiguous two-branch reset detected; original ordering retained.')
