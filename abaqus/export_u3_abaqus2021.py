# -*- coding: ascii -*-
"""Export a complete, selected nodal U3 eigenmode from an Abaqus 2021 ODB.

Compatible with Python 2.7. The ODB interface is required only for execution;
selection and export validation can be tested using stand-in ODB objects.
"""
from __future__ import print_function
import argparse
import csv
import math
import sys
from numbers import Integral


def finite(values):
    return all(not math.isnan(v) and not math.isinf(v) for v in values)


def collect_mode(odb, mode, step_name=None, instance_name=None):
    if isinstance(mode, bool) or not isinstance(mode, Integral) or mode < 1:
        raise ValueError('Mode number must be a positive integer')
    steps = odb.steps
    if step_name is None:
        if len(steps) != 1:
            raise ValueError('Select a step explicitly with --step')
        step_name = list(steps.keys())[0]
    if step_name not in steps:
        raise ValueError('Selected step does not exist: %s' % step_name)
    frames = steps[step_name].frames
    candidates = [f for f in frames if getattr(f, 'mode', None) == mode]
    if len(candidates) != 1:
        raise RuntimeError('Expected exactly one frame for mode %d in step %s' % (mode, step_name))
    fields = candidates[0].fieldOutputs
    if 'U' not in fields:
        raise RuntimeError('U field missing in selected frequency frame')
    instances = odb.rootAssembly.instances
    if instance_name is None:
        if len(instances) != 1:
            raise ValueError('Select a plate instance explicitly with --instance')
        instance_name = list(instances.keys())[0]
    if instance_name not in instances:
        raise ValueError('Selected instance does not exist: %s' % instance_name)
    coords = {}
    for node in instances[instance_name].nodes:
        xyz = tuple(float(v) for v in node.coordinates)
        if node.label in coords or len(xyz) != 3 or not finite(xyz):
            raise ValueError('Invalid or duplicate node coordinates: %s' % node.label)
        coords[node.label] = xyz
    if not coords:
        raise ValueError('Selected instance has no nodes')
    values = {}
    for v in fields['U'].values:
        if v.instance is None or v.instance.name != instance_name:
            continue
        label = v.nodeLabel
        if label not in coords:
            raise ValueError('Unknown displacement node: %s' % label)
        if label in values:
            raise ValueError('Duplicate displacement node: %s' % label)
        # Abaqus FieldValue.data and dataDouble depend on output precision.
        if str(getattr(v, 'precision', 'SINGLE_PRECISION')) == 'DOUBLE_PRECISION':
            components = v.dataDouble
        else:
            components = v.data
        if len(components) < 3 or not finite([float(components[2])]):
            raise ValueError('Missing or nonfinite U3 at node %s' % label)
        values[label] = float(components[2])
    if set(values) != set(coords):
        raise ValueError('Incomplete displacement field: %d of %d nodes' % (len(values), len(coords)))
    if not any(value != 0.0 for value in values.values()):
        raise ValueError('Selected mode has zero U3 norm')
    return [(instance_name, label) + coords[label] + (values[label],)
            for label in sorted(coords)]


def write_csv(path, rows):
    if not rows:
        raise ValueError('No displacement rows to export')
    # Abaqus 2021 uses Python 2.7; modern Python supports mock-based tests.
    if sys.version_info[0] == 2:
        f = open(path, 'wb')
    else:
        f = open(path, 'w', newline='')
    try:
        writer = csv.writer(f)
        writer.writerow(['instance', 'node', 'x', 'y', 'z', 'u3'])
        writer.writerows(rows)
    finally:
        f.close()


def main(argv=None):
    parser = argparse.ArgumentParser(description='Export a selected Abaqus U3 eigenmode')
    parser.add_argument('odb')
    parser.add_argument('mode', type=int)
    parser.add_argument('output')
    parser.add_argument('--step', help='Frequency step name; required for multi-step ODBs')
    parser.add_argument('--instance', help='Plate instance name; required for multi-instance ODBs')
    args = parser.parse_args(argv)
    from odbAccess import openOdb
    odb = openOdb(path=args.odb, readOnly=True)
    try:
        rows = collect_mode(odb, args.mode, args.step, args.instance)
        write_csv(args.output, rows)
        print('Exported %d nodal U3 values from mode %d to %s' %
              (len(rows), args.mode, args.output))
    finally:
        odb.close()


if __name__ == '__main__':
    main()
