#!/usr/bin/env python3
"""Check portable path spelling and case-insensitive OpenFOAM lnInclude names.

Scan existing tracked and non-ignored untracked files, not stale Git paths for
deleted files or generated build artifacts. No filesystem changes are made.
"""
from collections import defaultdict
from pathlib import Path, PurePosixPath
import subprocess
import sys
import unittest


def collisions(paths):
    components = defaultdict(set)
    includes = defaultdict(set)
    for path in paths:
        parts = PurePosixPath(path).parts
        for end in range(1, len(parts) + 1):
            prefix = '/'.join(parts[:end])
            components[prefix.casefold()].add(prefix)
        if len(parts) > 3 and parts[:2] == ('src', 'libSrc') and parts[-1].endswith(('.H', '.C', '.h', '.c')):
            includes[(parts[2], parts[-1].casefold())].add(path)
    result = [sorted(group) for group in components.values() if len(group) > 1]
    for group in includes.values():
        if len({PurePosixPath(path).name for path in group}) > 1:
            result.append(sorted(group))
    return result


class CollisionTests(unittest.TestCase):
    def test_directory_components(self):
        self.assertTrue(collisions(['src/Model/a.H', 'src/model/b.H']))

    def test_flattened_library_headers(self):
        self.assertTrue(collisions(['src/libSrc/lib/a/Model.H', 'src/libSrc/lib/b/model.H']))

    def test_distinct_template_suffix(self):
        self.assertFalse(collisions(['src/libSrc/lib/a/ModelTemplate.H', 'src/libSrc/lib/b/model.H']))

    def test_separate_libraries(self):
        self.assertFalse(collisions(['src/libSrc/one/a/Model.H', 'src/libSrc/two/b/model.H']))


def main():
    root = Path(__file__).resolve().parents[1]
    paths = subprocess.check_output(
        ['git', 'ls-files', '-z', '--cached', '--others', '--exclude-standard'],
        cwd=root, text=True).split('\0')
    paths = sorted({p for p in paths if p and (root / p).is_file()})
    errors = collisions(paths)
    for group in errors:
        print('Case-insensitive collision:\n  ' + '\n  '.join(group), file=sys.stderr)
    if errors:
        return 1
    print(f'Checked {len(paths)} files: no path or library lnInclude case collisions.')
    return 0


if __name__ == '__main__':
    if '--self-test' in sys.argv:
        unittest.main(argv=[sys.argv[0]])
    else:
        sys.exit(main())
