#!/usr/bin/env python3
"""Format real C++ sources using clang-format and OpenFOAM whitespace rules."""

import argparse
from pathlib import Path
import re
import shutil
import subprocess
import sys

from check_sources import EXTENSIONS, ROOT, directives, source_files, tokens


def foam_layout(text, parser):
    """Apply token-preserving bracket, operator and definition spacing."""
    data = text.encode('utf-8')
    root = parser.parse(data).root_node
    edits = []
    protected = [(len(text[:start].encode('utf-8')),
                  len(text[:end].encode('utf-8')))
                 for start, end, _ in directives(text)]

    def whitespace(start, end, value):
        """Queue only whitespace replacements; never rewrite C++ tokens."""
        if any(left <= start < right or start < left < end
               for left, right in protected):
            return
        if not data[start:end].strip():
            edits.append((start, end, value.encode('utf-8')))

    def before(position):
        """Find the beginning of whitespace preceding a token."""
        start = position
        while start and data[start - 1:start] in (b' ', b'\t', b'\n', b'\r'):
            start -= 1
        return start

    def after(position):
        """Find the first non-whitespace byte following a token."""
        end = position
        while end < len(data) and data[end:end + 1] in (b' ', b'\t', b'\n', b'\r'):
            end += 1
        return end

    def indentation(position):
        """Return the leading whitespace on the token's source line."""
        start = data.rfind(b'\n', 0, position) + 1
        return re.match(rb'[ \t]*', data[start:position])[0].decode('utf-8')

    def bracket_list(node):
        """Put multiline parentheses on their own OpenFOAM-style lines."""
        if node.type == 'argument_list' and node.parent.type == 'call_expression':
            function = node.parent.child_by_field_name('function')
            if (function and function.text == b'FatalIOErrorInFunction'
                    and len(node.named_children) == 1
                    and b'\n' not in node.named_children[0].text):
                argument = node.named_children[0]
                whitespace(before(node.start_byte), node.start_byte, '')
                whitespace(node.start_byte + 1, argument.start_byte, '')
                whitespace(argument.end_byte, node.end_byte - 1, '')
                if data[after(node.end_byte):].startswith(b'<<'):
                    whitespace(node.end_byte, after(node.end_byte),
                               '\n' + indentation(function.start_byte) + '    ')
                return
        parameters = [n for n in node.named_children
                      if n.type in ('parameter_declaration', 'optional_parameter_declaration')]
        if (node.start_point.row == node.end_point.row
                and not (node.type == 'parameter_list' and len(parameters) >= 3)):
            return
        opening = next((n for n in node.children if n.type == '('), None)
        closing = next((n for n in reversed(node.children) if n.type == ')'), None)
        if opening is None or closing is None:
            return
        indent = list_indentation(node)
        whitespace(before(opening.start_byte), opening.start_byte, '\n' + indent)
        whitespace(opening.end_byte, after(opening.end_byte), '\n' + indent + '    ')
        whitespace(before(closing.start_byte), closing.start_byte, '\n' + indent)
        entries = (parameters if node.type == 'parameter_list'
                   else node.named_children if node.type == 'argument_list'
                   else [])
        for parameter in entries:
            # Macro argument tuples can start with a missing parser type at
            # the preceding comma; align the first real byte, not that node.
            start = after(parameter.start_byte)
            whitespace(before(start), start,
                       '\n' + indent + '    ')

    def list_indentation(node):
        """Derive nested-call indentation from syntax, not clang's alignment."""
        owner = node.parent
        while owner is not None:
            if (owner.type in ('argument_list', 'parameter_list')
                    and owner.start_point.row != owner.end_point.row):
                return list_indentation(owner) + '    '
            if owner.type == 'field_initializer_list':
                return indentation(owner.parent.start_byte) + '    '
            if owner.type == 'function_definition':
                return indentation(owner.start_byte)
            if owner.type in ('compound_statement', 'field_declaration_list',
                              'translation_unit', 'declaration_list'):
                break
            owner = owner.parent
        return indentation(node.start_byte)

    def visit(node):
        """Visit syntax nodes, leaving macros and literals as C++ tokens."""
        if node.type in ('parameter_list', 'argument_list', 'condition_clause'):
            bracket_list(node)
        elif node.type in ('for_statement', 'for_range_loop'):
            opening = next((n for n in node.children if n.type == '('), None)
            closing = next((n for n in node.children if n.type == ')'), None)
            if opening and closing and opening.start_point.row != closing.end_point.row:
                bracket_list(node)
        elif node.type == 'base_class_clause':
            colon = node.children[0]
            indent = indentation(node.parent.start_byte)
            whitespace(before(colon.start_byte), colon.start_byte, '\n' + indent)
            whitespace(colon.end_byte, after(colon.end_byte), '\n' + indent + '    ')
        elif node.type == 'field_initializer_list':
            colon = node.children[0]
            indent = indentation(node.parent.start_byte)
            whitespace(before(colon.start_byte), colon.start_byte, '\n' + indent)
            whitespace(colon.end_byte, after(colon.end_byte), '\n' + indent + '    ')
            for initializer in node.named_children[1:]:
                start = initializer.start_byte
                line = data.rfind(b'\n', 0, start) + 1
                whitespace(line, start, indent + '    ')
        elif node.type == 'binary_expression':
            operator = node.child_by_field_name('operator')
            if operator and operator.type in ('*', '/'):
                left = before(operator.start_byte)
                right = after(operator.end_byte)
                if b'\n' not in data[left:operator.start_byte]:
                    whitespace(left, operator.start_byte, '')
                if b'\n' not in data[operator.end_byte:right]:
                    whitespace(operator.end_byte, right, '')
            if operator and operator.type == '<<':
                stream = node.child_by_field_name('left')
                while stream and stream.type == 'binary_expression':
                    stream = stream.child_by_field_name('left')
                if stream and re.match(
                        rb'(?:Info|Pout|Perr|Sout|Serr|os|Fatal\w*|Warning\w*)\b',
                        stream.text):
                    start = data.rfind(b'\n', 0, operator.start_byte) + 1
                    whitespace(start, operator.start_byte,
                               indentation(stream.start_byte) + '    ')
        elif node.type == 'qualified_identifier':
            qualified = node
            while qualified.parent.type == 'qualified_identifier':
                qualified = qualified.parent
            name = node.child_by_field_name('name')
            if (qualified.parent.type == 'function_declarator' and name
                    and b'\n' in data[node.start_byte:name.start_byte]):
                whitespace(before(name.start_byte), name.start_byte,
                           '\n' + indentation(qualified.start_byte))
        elif node.type == 'compound_statement':
            for left, right in zip(node.children, node.children[1:]):
                gap = data[left.end_byte:right.start_byte]
                if not gap.strip() and gap.count(b'\n') > 2:
                    whitespace(left.end_byte, right.start_byte,
                               '\n\n' + indentation(right.start_byte))
        elif node.type == 'function_definition':
            if node.parent.type in ('translation_unit', 'declaration_list',
                                     'template_declaration', 'preproc_if', 'preproc_ifdef'):
                end = after(node.end_byte)
                if end < len(data) and data[end:end + 1] not in (b'}', b'#'):
                    whitespace(node.end_byte, end, '\n\n\n' + indentation(end))
        for child in node.named_children:
            visit(child)

    visit(root)
    accepted = []
    for start, end, value in sorted(set(edits), key=lambda e: (e[0], -e[1])):
        if accepted and start < accepted[-1][1]:
            continue
        accepted.append((start, end, value))
    for start, end, value in reversed(accepted):
        data = data[:start] + value + data[end:]
    result = data.decode('utf-8')
    result = re.sub(r'\*/\n(?=#(?:ifndef|include))', '*/\n\n', result, count=1)
    result = re.sub(
        r'(?m)^(\s*)(Info|Pout|Perr|Sout|Serr|os) +<<',
        lambda m: m[1] + m[2].ljust(4) + '<<', result,
    )
    result = re.sub(
        r'(?m)^( +)(\|\||&&)(?= )',
        lambda m: ' ' * max(0, len(m[1]) - 3) + m[2], result,
    )
    return class_layout(result, parser)


def class_layout(text, parser):
    """Indent class members beneath their OpenFOAM section headings."""
    lines = text.splitlines()
    extra = [0] * len(lines)
    literal_rows = set()
    headings = re.compile(
        r'// (?:Private|Protected|Public|Static|Generated|Constructors|'
        r'Selectors|Member|Friend|IO|Access|Check|Edit|Write|Operators|'
        r'Enumerations|Data|Destructor|Declare)\b')

    def visit(node):
        if node.type in ('raw_string_literal', 'string_literal'):
            literal_rows.update(range(node.start_point.row,
                                      node.end_point.row + 1))
        if (node.type == 'field_declaration_list'
                and node.parent.type == 'class_specifier'):
            previous = None
            for child in node.named_children:
                value = child.text.decode('utf-8')
                special = re.match(
                    r'(?:TypeName|ClassName|declareRunTimeSelectionTable)\s*\('
                    r'|(?:virtual\s+)?~', value)
                if (child.type == 'access_specifier'
                        or (child.type == 'comment' and headings.match(value))
                        or special):
                    for row in range(child.start_point.row, child.end_point.row + 1):
                        extra[row] -= 4
                    if (special and previous is not None
                            and previous.type == 'comment'
                            and not headings.match(previous.text.decode('utf-8'))):
                        for row in range(previous.start_point.row, previous.end_point.row + 1):
                            extra[row] -= 4
                previous = child
        for child in node.named_children:
            visit(child)

    visit(parser.parse(text.encode('utf-8')).root_node)
    for row, line in enumerate(lines):
        if row in literal_rows:
            continue
        if line.strip() and not line.lstrip().startswith('#'):
            lines[row] = line[-extra[row]:].rstrip() if extra[row] < 0 else line.rstrip()
        else:
            lines[row] = line.rstrip()
    return '\n'.join(lines) + '\n'


def main():
    """Check by default; require --write before replacing source contents."""
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('--clang-format', default='clang-format')
    args.add_argument('--write', action='store_true')
    args.add_argument('files', nargs='*', type=Path)
    options = args.parse_args()
    executable = shutil.which(options.clang_format)
    if executable is None:
        args.error('clang-format 20 is required for formatting')
    version = subprocess.check_output([executable, '--version'], text=True)
    if not re.search(r'version 20\.', version):
        args.error('Use clang-format 20; other versions can change the layout')
    try:
        from tree_sitter import Language, Parser
        import tree_sitter_cpp
    except ImportError:
        args.error('Formatting requires tree-sitter and tree-sitter-cpp')
    parser = Parser(Language(tree_sitter_cpp.language()))
    paths = []
    for selected in options.files:
        if selected.is_symlink():
            args.error(f'Use the real source, not a generated link: {selected}')
        path = selected.resolve()
        try:
            relative = path.relative_to(ROOT)
        except ValueError:
            args.error(f'Source path is outside this repository: {selected}')
        if (not path.is_file() or path.suffix not in EXTENSIONS
                or any(part in ('lnInclude', 'platforms') or part.startswith('linux')
                       for part in relative.parts)):
            args.error(f'Not a real C++ source input: {selected}')
        paths.append(path)
    if not options.files:
        paths = list(source_files())
    changed = []
    for path in paths:
        before = path.read_text(encoding='utf-8')
        formatted = subprocess.run(
            [executable, '--style=file:' + str(ROOT / '.clang-format'), str(path)],
            check=True, capture_output=True, text=True,
        ).stdout
        after = foam_layout(formatted, parser)
        if ([entry[2] for entry in directives(before)]
                != [entry[2] for entry in directives(after)]):
            raise RuntimeError(f'{path}: formatter changed directive boundaries')
        if list(tokens(before, omit_braces=True)) != list(tokens(after, omit_braces=True)):
            raise RuntimeError(f'{path}: formatter changed non-brace C++ tokens')
        if before == after:
            continue
        changed.append(str(path.relative_to(ROOT)))
        if options.write:
            path.write_text(after, encoding='utf-8')
    action = 'Formatted' if options.write else 'Would format'
    print(f'{action} {len(changed)} of {len(paths)} source files.')
    return bool(changed) and not options.write


if __name__ == '__main__':
    sys.exit(main())
