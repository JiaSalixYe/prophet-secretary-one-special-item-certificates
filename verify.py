"""Verify one numerical claim. Every invocation starts from scratch."""
import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT/'single/checker'), str(ROOT/'two')]


def single():
    from check_certificate import consts, check_claim, check_certificate_cover
    path = ROOT/'single/certificate/J0_certificate.json'
    data = json.loads(path.read_text())
    if data['constants']['Gamma0'] != '0.72228181114':
        raise ValueError('Unexpected single-threshold target')
    gamma, d = consts(data)
    for claim in data['claims']:
        print('Checking '+claim['id'], flush=True)
        result = check_claim(claim, d, gamma, path.parent)
        if not result.ok:
            raise ValueError(result.detail)
        print(result.detail, flush=True)
    cover = check_certificate_cover(data, path.parent)
    if not cover.ok:
        raise ValueError(cover.detail)
    return dict(verified=True, gamma=str(gamma), claim='J(c)<0 for every 0<c<1',
                coverage=cover.detail)


def upper():
    from check_upper import certify
    from fractions import Fraction
    result = certify(json.loads((ROOT/'two/upper_input.json').read_text()))
    if Fraction(result['upper']) > Fraction('0.722635384393573'):
        raise ValueError('Upper enclosure exceeds the stated target')
    return dict(verified=True, **result)


def main():
    if not __debug__:
        raise SystemExit('Run without -O: assertions must remain enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('claim', choices=('single', 'lower', 'upper'))
    args = parser.parse_args()
    if args.claim == 'lower':
        from verify_lower import verify
        result = verify()
    else:
        result = single() if args.claim == 'single' else upper()
    print(json.dumps(result, indent=2), flush=True)


if __name__ == '__main__':
    main()
