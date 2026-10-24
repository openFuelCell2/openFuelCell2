#!/usr/bin/env python3
"""Check C++ documentation/whitespace and compare source-token snapshots."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import sys


ROOT = Path(__file__).resolve().parents[2]
EXTENSIONS = {'.C', '.H', '.c', '.h', '.cc', '.cpp', '.cxx', '.hpp', '.hh'}
TOKEN = re.compile(
    r'(?P<raw>(?:u8|u|U|L)?R"(?P<delimiter>[^ ()\\\t\r\n]{0,16})\('
    r'.*?\)(?P=delimiter)")'
    r'|(?P<string>(?:u8|u|U|L)?"(?:\\.|[^"\\])*")'
    r"|(?P<char>(?:u8|u|U|L)?'(?:\\.|[^'\\])*')"
    r'|(?P<comment>//[^\n]*|/\*.*?\*/)'
    r'|(?P<space>\s+)'
    r'|(?P<word>[A-Za-z_$][A-Za-z_0-9$]*)'
    r'|(?P<number>(?:\d+(?:\.\d*)?|\.\d+)(?:[eEpP][+-]?\d+)?[A-Za-z_0-9]*)'
    r'|(?P<operator><=>|>>=|<<=|->\*|\.\*|::|->|\+\+|--|&&|\|\||==|!='
    r'|<=|>=|\+=|-=|\*=|/=|%=|&=|\|=|\^=|<<|>>|##|\.\.\.|.)',
    re.S,
)


def source_files():
    """Yield real C++ inputs, excluding build output and generated includes."""
    for path in sorted((ROOT / 'src').rglob('*')):
        if (not path.is_file() or path.is_symlink()
                or path.suffix not in EXTENSIONS):
            continue
        if ('lnInclude' in path.parts or 'platforms' in path.parts
                or any(part.startswith('linux') for part in path.parts)):
            continue
        yield path


def tokens(text, omit_braces=False):
    """Preserve literals/operators while ignoring only comments and spacing."""
    for match in TOKEN.finditer(text):
        if match.lastgroup in ('space', 'comment'):
            continue
        token = match[0]
        if token == '\\' and re.match(r'[ \t]*\r?\n', text[match.end():]):
            continue
        # C++11 permits adjacent closing template brackets without a space.
        if token == '>>':
            yield '>'
            yield '>'
            continue
        if omit_braces and token in ('{', '}'):
            continue
        yield token


def digest(values):
    """Hash token boundaries as well as spellings to detect accidental edits."""
    encoded = json.dumps(list(values), ensure_ascii=False).encode('utf-8')
    return hashlib.sha256(encoded).hexdigest()


def directives(text):
    """Yield logical preprocessor spans and their token sequence.

    A global token comparison alone cannot detect a lost macro continuation.
    Keep directive boundaries while ignoring harmless line-splice reflow.
    """
    end = 0
    for match in TOKEN.finditer(text):
        if match.start() < end or match[0] != '#':
            continue
        start = text.rfind('\n', 0, match.start()) + 1
        if text[start:match.start()].strip():
            continue
        position = match.start()
        while True:
            newline = text.find('\n', position)
            if newline < 0:
                end = len(text)
                break
            end = newline + 1
            if not text[position:newline].rstrip().endswith('\\'):
                break
            position = end
        yield start, end, list(tokens(text[start:end]))


def snapshot():
    """Record the current working tree, not HEAD, so user changes are retained."""
    result = {}
    for path in source_files():
        text = path.read_text(encoding='utf-8')
        result[str(path.relative_to(ROOT))] = {
            'text': text,
            'tokens': digest(tokens(text)),
            'non_brace_tokens': digest(tokens(text, omit_braces=True)),
        }
    return result


def check():
    """Check whitespace and class-level documentation without a compiler."""
    errors = []
    count = 0
    for path in source_files():
        count += 1
        text = path.read_text(encoding='utf-8')
        relative = str(path.relative_to(ROOT))
        for number, line in enumerate(text.splitlines(), 1):
            if '\t' in line:
                errors.append(f'{relative}:{number}: tab character')
            if line.rstrip() != line:
                errors.append(f'{relative}:{number}: trailing whitespace')
        if path.suffix not in ('.H', '.h', '.hpp', '.hh'):
            continue
        if not re.search(r'(?m)^Description\s*$', text):
            errors.append(f'{relative}: missing header Description')
        code = re.sub(r'/\*.*?\*/|//[^\n]*', '', text, flags=re.S)
        if (re.search(r'\b(?:class|struct)\s+\w+\s*(?=[:{])', code)
                and not re.search(r'(?m)^Class\s*$', text)):
            errors.append(f'{relative}: missing Class documentation')
        preamble = text.split('\\*---------------------------------------------------------------------------*/', 1)[0]
        source_block = re.search(r'(?m)^SourceFiles\n((?:[ \t].*\n|\n)+)',
                                 preamble + '\n')
        if source_block:
            for name in re.findall(r'(?m)^\s+(\S+\.[CH])\s*$', source_block[1]):
                if not (path.parent / name).is_file():
                    errors.append(f'{relative}: missing SourceFiles target {name}')
    for error in errors:
        print(error)
    print(f'Checked {count} C++ files; {len(errors)} findings.')
    return bool(errors)


def compare(baseline, allow_added_braces):
    """Reject numerical/API token edits during formatting and documentation."""
    errors = []
    braced = []
    for relative, before in baseline.items():
        path = ROOT / relative
        if not path.is_file():
            errors.append(f'{relative}: source removed')
            continue
        text = path.read_text(encoding='utf-8')
        if ([entry[2] for entry in directives(text)]
                != [entry[2] for entry in directives(before['text'])]):
            errors.append(f'{relative}: preprocessor directive boundary change')
            continue
        if digest(tokens(text)) == digest(tokens(before['text'])):
            continue
        if (allow_added_braces and digest(tokens(text, omit_braces=True))
                == digest(tokens(before['text'], omit_braces=True))):
            old_braces = [t for t in tokens(before['text']) if t in ('{', '}')]
            new_braces = [t for t in tokens(text) if t in ('{', '}')]
            if len(new_braces) >= len(old_braces):
                braced.append(relative)
                continue
        errors.append(f'{relative}: non-formatting token change')
    for error in errors:
        print(error)
    print(f'Compared {len(baseline)} files; {len(errors)} token mismatches; '
          f'{len(braced)} files have added control braces.')
    for relative in braced:
        print(f'  Review control braces: {relative}')
    return bool(errors)


def main():
    """Run a non-mutating audit or write an explicitly requested snapshot."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--snapshot', type=Path)
    parser.add_argument('--compare', type=Path)
    parser.add_argument('--allow-added-braces', action='store_true')
    args = parser.parse_args()
    if args.snapshot:
        if args.snapshot.exists():
            parser.error('Snapshot already exists; choose a new output path')
        data = snapshot()
        args.snapshot.write_text(json.dumps(data), encoding='utf-8')
        print(f'Recorded {len(data)} source files in {args.snapshot}')
        return 0
    if args.compare:
        baseline = json.loads(args.compare.read_text(encoding='utf-8'))
        return compare(baseline, args.allow_added_braces)
    return check()


if __name__ == '__main__':
    sys.exit(main())
