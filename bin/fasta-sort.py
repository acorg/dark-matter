#!/usr/bin/env python

import argparse
import re
import sys

from dark.reads import Reads, addFASTACommandLineOptions, parseFASTACommandLineOptions

parser = argparse.ArgumentParser(
    description=(
        "Write sorted FASTA/Q to stdout. Sorting is by sequence id, "
        "then by sequence, then by quality (if FASTQ)"
    )
)

# TODO: Support multiple regexes and apply them one by one to allow matching on
# different regions in an arbitrary order.
parser.add_argument(
    "--regex",
    help=(
        "A regular expression to specify a region (or regions) to extract "
        "from sequence ids to sort on. Regions will be converted to "
        "integers if possible."
    ),
)


parser.add_argument(
    "--reverse", "-r", action="store_true", help="Sort by decreasing value."
)

parser.add_argument(
    "--length", "-l", action="store_true", help="Sort by sequence length."
)

parser.add_argument(
    "--keyIdFunc",
    metavar="FILE",
    help=(
        "The name of a Python file to evaluate that must define a 'key' "
        "function to be used for sorting. The function will be called "
        "with a sequence id and must return a value to sort on."
    ),
)

parser.add_argument(
    "--keyReadFunc",
    metavar="FILE",
    help=(
        "The name of a Python file to evaluate that must define a 'key' "
        "function to be used for sorting. The function will be called "
        "with a read and must return a value to sort on."
    ),
)

parser.add_argument(
    "--keyIdLambda",
    metavar="LAMBDA",
    help=(
        "A Python lambda expression, given on the command line, to be "
        "used for sorting. It will be called with a sequence id and "
        "must return a value to sort on."
    ),
)

parser.add_argument(
    "--keyReadLambda",
    metavar="LAMBDA",
    help=(
        "A Python lambda expression, given on the command line, to be "
        "used for sorting. It will be called with a read and must "
        "return a value to sort on."
    ),
)

addFASTACommandLineOptions(parser)
args = parser.parse_args()

keyOptions = (
    args.regex,
    args.length,
    args.keyIdFunc,
    args.keyReadFunc,
    args.keyIdLambda,
    args.keyReadLambda,
)

if sum(map(bool, keyOptions)) > 1:
    raise ValueError(
        "cannot pass more than one of --regex, --length, --keyIdFunc, "
        "--keyReadFunc, --keyIdLambda, --keyReadLambda"
    )

reads = parseFASTACommandLineOptions(args)

if args.keyReadLambda:
    key = eval(args.keyReadLambda)

elif args.keyIdLambda:
    idKey = eval(args.keyIdLambda)

    def key(read):
        return idKey(read.id)

elif args.keyReadFunc:
    with open(args.keyReadFunc) as fp:
        code = fp.read()

    namespace: dict[str, object] = {}
    exec(code, namespace)

    try:
        key = namespace["key"]
    except KeyError:
        print(
            f"The file {args.keyReadFunc!r} does not define a 'key' function.",
            file=sys.stderr,
        )
        sys.exit(1)

elif args.keyIdFunc:
    with open(args.keyIdFunc) as fp:
        code = fp.read()

    namespace: dict[str, object] = {}
    exec(code, namespace)

    try:
        idKey = namespace["key"]
    except KeyError:
        print(
            f"The file {args.keyIdFunc!r} does not define a 'key' function.",
            file=sys.stderr,
        )
        sys.exit(1)

    def key(read):
        return idKey(read.id)

elif args.regex:
    regex = re.compile(args.regex)

    if regex.groups == 0:
        print(
            "You have passed a regular expression that has no capturing "
            "group(s) specified using (...).",
            file=sys.stderr,
        )
        sys.exit(1)

    def key(read):
        result = []
        match = regex.search(read.id)
        if match:
            for text in match.groups():
                try:
                    value = int(text)
                except ValueError:
                    value = text
                result.append(value)
        return result

elif args.length:
    key = len

else:

    def key(read):
        return read.id


Reads(sorted(reads, key=key, reverse=args.reverse)).save(
    sys.stdout, "fastq" if args.fastq else "fasta"
)
