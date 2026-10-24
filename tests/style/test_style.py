#!/usr/bin/env python3
"""Exercise the source-token guard and optional OpenFOAM layout formatter."""

import os
import shutil
import subprocess
import unittest

from check_sources import ROOT, digest, directives, source_files, tokens


class TokenTests(unittest.TestCase):
    """Detect edits that must not be hidden by source cleanup."""

    def test_comments_and_spacing(self):
        self.assertEqual(list(tokens('a*b; // note\n')),
                         list(tokens('a * b; /* note */')))

    def test_literals_are_not_comments(self):
        text = 'const char* url = "https://host/*path*/";'
        self.assertIn('"https://host/*path*/"', list(tokens(text)))
        self.assertNotEqual(digest(tokens(text)),
                            digest(tokens(text.replace('host', 'other'))))

    def test_raw_literal(self):
        literal = 'R"tag(// line\n/* block */ "quoted")tag"'
        self.assertEqual(list(tokens(literal)), [literal])

    def test_numeric_and_operator_changes(self):
        for changed in ('j = 1e-6*T;', 'j = 1e-7/T;', 'j += 1e-7*T;'):
            self.assertNotEqual(digest(tokens('j = 1e-7*T;')),
                                digest(tokens(changed)))

    def test_brace_mode_is_explicit(self):
        before, after = 'if (ok) f();', 'if (ok) { f(); }'
        self.assertNotEqual(list(tokens(before)), list(tokens(after)))
        self.assertEqual(list(tokens(before, omit_braces=True)),
                         list(tokens(after, omit_braces=True)))

    def test_macro_continuations(self):
        before = '#define ADD(a, b) a + b\n'
        after = '#define ADD(a, b) ' + '\\' + '\n    a + b\n'
        self.assertEqual(list(tokens(before)), list(tokens(after)))

    def test_adjacent_template_closers(self):
        self.assertEqual(list(tokens('List<List<scalar> >')),
                         list(tokens('List<List<scalar>>')))

    def test_lost_macro_continuation_is_detected(self):
        before = '#define RUN ' + '\\' + '\n    call();\n'
        after = '#define RUN\n    call();\n'
        self.assertEqual(list(tokens(before)), list(tokens(after)))
        self.assertNotEqual([d[2] for d in directives(before)],
                            [d[2] for d in directives(after)])

    def test_directives_inside_literals_are_ignored(self):
        self.assertEqual(list(directives('R"tag(\n#define IGNORE\n)tag"')), [])

    def test_source_inventory_excludes_generated_links(self):
        paths = list(source_files())
        self.assertTrue(paths)
        for path in paths:
            self.assertFalse(path.is_symlink())
            self.assertNotIn('lnInclude', path.relative_to(ROOT).parts)
            self.assertFalse(any(p.startswith('linux') for p in path.parts))


class LayoutTests(unittest.TestCase):
    """Use optional developer tools; they are not solver dependencies."""

    @classmethod
    def setUpClass(cls):
        cls.executable = shutil.which(os.environ.get('STYLE_CLANG_FORMAT',
                                                     'clang-format'))
        if not cls.executable:
            raise unittest.SkipTest('clang-format is not installed')
        version = subprocess.check_output([cls.executable, '--version'], text=True)
        if 'version 20.' not in version:
            raise unittest.SkipTest('clang-format 20 is required')
        try:
            from tree_sitter import Language, Parser
            import tree_sitter_cpp
        except ImportError:
            raise unittest.SkipTest('tree-sitter development packages unavailable')
        cls.parser = Parser(Language(tree_sitter_cpp.language()))

    def format(self, text):
        """Run the same two-stage formatter used on real source files."""
        from format_sources import foam_layout
        output = subprocess.check_output(
            [self.executable, '--style=file:' + str(ROOT / '.clang-format')],
            input=text, text=True,
        )
        return foam_layout(output, self.parser)

    def check_layout(self, text):
        """Require a stable second pass and unchanged non-brace tokens."""
        result = self.format(text)
        self.assertEqual(result, self.format(result))
        self.assertEqual(list(tokens(text, omit_braces=True)),
                         list(tokens(result, omit_braces=True)))
        self.assertEqual([d[2] for d in directives(text)],
                         [d[2] for d in directives(result)])
        return result

    def test_nested_constructor_calls(self):
        result = self.check_layout(
            'Thing::Thing() : field_(IOobject("field", time(), mesh, '
            'IOobject::NO_READ, IOobject::AUTO_WRITE), mesh, Zero) {}\n')
        self.assertIn('\n    field_\n    (\n        IOobject\n        (', result)
        self.assertIn('\n            IOobject::NO_READ,', result)

    def test_runtime_selection_macro(self):
        self.check_layout(
            'class Model { public: declareRunTimeSelectionTable(autoPtr, '
            'Model, dictionary, (const fvMesh& mesh, const word& name), '
            '(mesh, name)); };\n')

    def test_control_braces(self):
        result = self.check_layout('void f() { if (a) b(); else c(); }\n')
        self.assertIn('if (a)\n    {', result)
        self.assertIn('else\n    {', result)

    def test_parameters_and_arithmetic(self):
        result = self.check_layout(
            'double f(double a, double b, double c) { return a*b/c; }\n')
        self.assertIn('f\n(\n    double a,\n    double b,\n    double c\n)', result)
        self.assertIn('return a*b/c;', result)

    def test_macro_body_preserves_logical_lines(self):
        self.check_layout('#define DEFINE(X) ' + '\\' + '\n'
                          '    call(X, one, two); ' + '\\' + '\n'
                          '    call(X, three, four);\n'
                          'void f() {}\n')

    def test_class_member_sections(self):
        result = self.check_layout(
            'class Model {\n    // Private Data\n    //- Coefficient.\n'
            '    scalar value_;\npublic:\n    //- Runtime type information.\n'
            '    TypeName("Model");\n    // Constructors\n    Model();\n'
            '    //- Destructor\n    virtual ~Model();\n};\n')
        self.assertIn('    // Private Data\n        //- Coefficient.', result)
        self.assertIn('\n        scalar value_;', result)
        self.assertIn('\n    TypeName("Model");', result)
        self.assertIn('\n        Model();', result)
        self.assertIn('\n    virtual ~Model();', result)

    def test_split_constructor_name(self):
        result = self.check_layout(
            'Foam::utilizationInletVelocityFvPatchVectorField::\n'
            '    utilizationInletVelocityFvPatchVectorField\n'
            '    (const fvPatch& patch, const Field& field) : Base(patch, field) {}\n')
        self.assertIn('Foam::utilizationInletVelocityFvPatchVectorField::\n'
                      'utilizationInletVelocityFvPatchVectorField\n(\n', result)
        self.assertIn('\n    const fvPatch& patch,', result)

    def test_error_stream_alignment(self):
        result = self.check_layout(
            'void f() { FatalIOErrorInFunction(dict) << '
            '"A diagnostic message longer than the configured column limit for this test" '
            '<< exit(FatalIOError); }\n')
        self.assertIn('FatalIOErrorInFunction(dict)\n        <<', result)
        self.assertIn('\n        << exit(FatalIOError);', result)

    def test_class_raw_literal_is_unchanged(self):
        self.check_layout('class Model { const char* text = R"tag(first  \n'
                          'second  \n)tag"; };\n')

    def test_class_member_column_limit(self):
        result = self.check_layout(
            'class Model { public: void correctSpecies(const phaseModel&, '
            'const activationOverpotentialModel&); };\n')
        self.assertTrue(all(len(line) <= 80 for line in result.splitlines()))


if __name__ == '__main__':
    unittest.main()
