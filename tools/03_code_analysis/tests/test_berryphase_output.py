"""Compile the production outFormat body in isolation (not a full ABACUS test).

Run with Python 3 and a C++11 compiler. No repository file is generated or edited.
The small harness replaces only the berryphase declaration, not its method body.
"""

import os
from pathlib import Path
import re
import subprocess
import tempfile
import unittest


class BerryOutputTest(unittest.TestCase):
    def test_small_signed_values_round_trip(self):
        root = Path(__file__).resolve().parents[3]
        source = root / "source/source_io/module_unk/berryphase.cpp"
        text = source.read_text(encoding="utf-8")
        match = re.search(
            r"std::string berryphase::outFormat\([^{}]+\) const\s*\{[^{}]*\}",
            text,
        )
        self.assertIsNotNone(match, "production outFormat body not found")
        harness = r'''
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include "source_base/vector3.h"
class berryphase {
public:
    std::string outFormat(double, double, ModuleBase::Vector3<double>) const;
};
'''
        harness += match.group(0)
        harness += r'''
int main() {
    const berryphase formatter;
    const ModuleBase::Vector3<double> project(-2.345678901234567e-12,
                                               3.456789012345678e-9,
                                               0.0);
    std::cout << formatter.outFormat(1.234567890123456e-11,
                                     0.8765432109876543, project);
}
'''
        with tempfile.TemporaryDirectory(prefix="berry-output-test-") as build:
            cpp = Path(build) / "test.cpp"
            binary = Path(build) / "test"
            cpp.write_text(harness, encoding="utf-8", newline="\n")
            compiler = os.environ.get("CXX", "g++")
            subprocess.run(
                [compiler, "-std=c++11", "-I", str(root / "source"),
                 str(cpp), "-o", str(binary)], check=True,
            )
            output = subprocess.check_output([str(binary)], text=True)
        self.assertIn("  (mod ", output)
        self.assertTrue(output.endswith(") "))
        tokens = re.findall(r"[-+]?\d+\.\d+(?:[eE][-+]?\d+)?", output)
        self.assertEqual(len(tokens), 5)
        expected = [1.234567890123456e-11, 0.8765432109876543,
                    -2.345678901234567e-12, 3.456789012345678e-9, 0.0]
        for token, value in zip(tokens, expected):
            parsed = float(token)
            tolerance = abs(value) * 2e-15
            self.assertLessEqual(abs(parsed - value), tolerance)
            self.assertRegex(token, r"^-?\d\.\d{15}e[-+]\d+$")


if __name__ == "__main__":
    unittest.main()
