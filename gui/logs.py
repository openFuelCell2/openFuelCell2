# openFuelCell2
# Multi-region, multiphysics simulation of fuel cells and electrolyzers.
# Copyright (C) 2026 Forschungszentrum Jülich GmbH
# SPDX-License-Identifier: GPL-3.0-or-later

"""Extract available solver diagnostics without inferring nonlinear convergence."""

import re


NUMBER = r'[-+]?(?:\d*\.\d+|\d+\.?\d*)(?:[eE][-+]?\d+)?'
TIME = re.compile(r'^Time = (' + NUMBER + r')\s*$')
RESIDUAL = re.compile(r'Solving for ([^,]+), Initial residual = (' + NUMBER + ')')
CONTROL = re.compile(r'ibar:\s*(' + NUMBER + r')\s+voltage:\s*(' + NUMBER + ')')


def parse_log(content):
    """Keep every coupling sample; unlabelled flow regions stay unscoped."""
    time, coupling, region = None, None, 'unscoped'
    residuals, controls, reactions = {}, {}, []
    for line in content.splitlines():
        match = TIME.match(line)
        if match:
            time, coupling, region = float(match[1]), None, 'unscoped'
        match = re.search(r'coupling iteration (\d+)/(\d+)', line)
        if match:
            coupling = int(match[1])
        match = re.match(r'Solve for region ([^:]+):', line)
        if match:
            region = match[1]
        elif line.startswith('Solve for single') or 'Solving for temperature:' in line:
            region = 'main' if 'temperature:' in line else 'unscoped'
        match = RESIDUAL.search(line)
        if match:
            key = region + '/' + match[1]
            residuals.setdefault(key, []).append(
                {'time': time, 'coupling': coupling, 'value': float(match[2])})
        match = CONTROL.search(line)
        if match:
            controls.setdefault(region, []).append(
                {'time': time, 'coupling': coupling,
                 'ibar': float(match[1]), 'voltage': float(match[2])})
        match = re.search(r'Reaction current (\S+) in (\S+) = (' + NUMBER + ') A', line)
        if match:
            reactions.append({'reaction': match[1], 'region': match[2],
                              'value': float(match[3]), 'time': time})
    return {'residuals': residuals, 'controls': controls, 'reactions': reactions,
            'last_time': time, 'fatal': 'FOAM FATAL' in content,
            'end_marker': bool(re.search(r'^End\s*$', content, re.M))}


def read_log(path):
    """Read a bounded tail; explicitly report when earlier history is omitted."""
    if not path.is_file():
        return {'text': '', 'truncated': False, **parse_log('')}
    limit = 2 * 1024 * 1024
    with path.open('rb') as stream:
        size = path.stat().st_size
        stream.seek(max(0, size - limit))
        data = stream.read(limit)
    content = data.decode('utf-8', errors='replace')
    if size > limit:
        content = content.partition('\n')[2]
    return {'text': content, 'truncated': size > limit, **parse_log(content)}
