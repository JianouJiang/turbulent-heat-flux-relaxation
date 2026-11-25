#!/usr/bin/env python3
"""Download the public DNS statistics that this repository reads, and verify them.

    python3 -I data/fetch_public_data.py                    all six databases (68 files, about 8 MB)
    python3 -I data/fetch_public_data.py lee_moser hoyas    only the named databases
    python3 -I data/fetch_public_data.py --check            verify what is already on disk, download nothing
    python3 -I data/fetch_public_data.py --list             print the files, their addresses and checksums

Files are written to `reference_data/` in the repository root, or to the directory named by the environment
variable HEATFLUX_REFERENCE_DATA (or by --directory). Every file is compared with the SHA-256 digest recorded
below, which is the digest of the version the results in `results/` were computed from; a file that does not
match is not kept. Nothing is downloaded twice: a file already present with the right digest is left alone.

The data belong to their authors and are not redistributed with this repository. Each database asks to be
cited; the script prints the references, and they are listed in data/README.md.

Only the standard library is used, so the script also runs in isolated mode (`python3 -I`).
"""
import argparse
import hashlib
import os
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CLIENT = 'Mozilla/5.0 (compatible; public-dns-statistics-fetch/1.0; Python-urllib)'
TRIALS = 3

DATABASES = {
    'kawamura': dict(
        title='Kawamura laboratory, Tokyo University of Science: turbulent channel flow with heat transfer',
        page='http://www.rs.tus.ac.jp/~t2lab/db/poi/poi.html',
        base='https://www.rs.tus.ac.jp/~t2lab/db/poi/text/',
        folder='kawamura_poiseuille',
        terms='"The data base may be used without notification to the author\'s laboratory with reference given '
              'below" (header of every file; the references of each case are in section 2 of its file).',
        cite=['H. Kawamura, K. Ohsaka, H. Abe & K. Yamamoto (1998), Int. J. Heat Fluid Flow 19, 482-491.',
              'H. Kawamura, H. Abe & K. Shingai (2000), in Turbulence, Heat and Mass Transfer 3 '
              '(ed. Y. Nagano, K. Hanjalic & T. Tsuji), pp. 15-32. Aichi Shuppan.',
              'H. Abe, H. Kawamura & Y. Matsuo (2001), ASME J. Fluids Eng. 123, 382-393.',
              'H. Abe, H. Kawamura & Y. Matsuo (2004), Int. J. Heat Fluid Flow 25, 404-419.',
              'Y. Seki, K. Iwamoto & H. Kawamura (2006), in Turbulence, Heat and Mass Transfer 5 '
              '(ed. K. Hanjalic, Y. Nagano & S. Jakirlic), pp. 301-304.',
              'M. Kozuka, Y. Seki & H. Kawamura (2008), in Proc. 7th Int. Symp. on Engineering Turbulence '
              'Modelling and Measurements, vol. 1, pp. 163-168.'],
        files={
            'Poi1020_4th_A_uhf071.dat': 'e650dbd3992984444b30507606e8b8f346afa7e33d5c6203911501451c6fa52c',
            'Poi1020_4th_A_ver2.dat': 'a5b8251fdc8d5bc53b955ecfb79428bda72898cd33ebd030971d7f3f6a4fef04',
            'Poi180_2nd_A.dat': '82f1b30ac351394b054d12a1c89f24c809cbdcae75d2d5c5fa9ff817436c217c',
            'Poi180_2nd_A_uhf0025.dat': '39acaff7fb598bea3dc8117267ea111eace152be9d73ad36f39dbfe51394531b',
            'Poi180_2nd_A_uhf005.dat': 'a075913089892b26b7b20bb4f3aa51027d822104682541d551fbe5131d5f56f1',
            'Poi180_2nd_A_uhf01.dat': 'd9a1a3a163a83aaa54ce24b7bf65d30016c3e1ace1dab4b58aced45c7d317766',
            'Poi180_2nd_A_uhf02.dat': '953ea706ca449205139e72e9a79b3299466890286958cca7d96ea49b1268d135',
            'Poi180_2nd_A_uhf04.dat': '7d54fcbc456b94dda160bd7c54b5a8adf827cc8e7e5f7880110a2f695b590b62',
            'Poi180_2nd_A_uhf06.dat': '0d07e98e697e0eacaedbc7d7c3e0be2ef68cbb19f317784796c81e5e0ed28d1d',
            'Poi180_2nd_A_uhf071.dat': 'eac346e201dd72019da73742d9ec30305336923c03b4ca97d9feca99f97bc099',
            'Poi180_2nd_B.dat': '04cde971c26397aa75065d2a9212843314a62870ca6dac79979cc49ae4e20b92',
            'Poi180_2nd_B_uhf5.dat': 'de9c8b6ac0f93b50a3975e811c612a65807f952e3b13745a637931a8c237b562',
            'Poi180_4th_C.dat': '2fa1f4da69357aeb386ba5126faea6583ed284d83d0c2d505c04aac303c59906',
            'Poi180_4th_C_uhf071.dat': '8c7ce1ffa0592df506f3adf0aaf0bbda2e02f2fa05b4311329c5aa817a89adef',
            'Poi180_4th_D.dat': '5693e2d56f398ee36ed2491fb44ef0e1c4575cedac71af5ede3d180355c611b6',
            'Poi180_4th_D_uhf071.dat': 'a0cfb15e95121e24a9f5ff82ca27806b6bb0aed9d0dbf5c81945049b32d3349a',
            'Poi180_4th_D_uhf1.dat': '15d79b6cb68571b5f4120610470a33e2fce819248bf8aae60cba2f69d586407a',
            'Poi180_4th_D_uhf2.dat': '916e00a93b984cb67cf1cdc3b66fdc01593c398cc59c4d3ed2351a510dc504ca',
            'Poi180_4th_E.dat': '8bbf90c850d7dc525e83f3d7b346707d45ce8f5fad889976e720b2ddfcdcb36c',
            'Poi180_4th_E_uhf10.dat': '119af77cbf4893b39ef01cfdb62208d1a7dc556f677826a3d94467538e5345db',
            'Poi180_4th_E_uhf7.dat': '4d0e8dc941528db23575566476e8a5f9d01cc2c450f26ee072bce9d672590bbf',
            'Poi395_2nd_A.dat': 'b818e784b6650a5a0138280a7b68578284525fd101bfaf6c4795f6335091626a',
            'Poi395_2nd_A_uhf071.dat': '5ac20c195dfb20bb8a48f9b7dd16b3914f2fe24cbd502e528cd477399e6ad5f6',
            'Poi395_4th_C.dat': 'a0335c979e3a6bbfb4b3fbe316acfe48a5e0a174a4c38dbb907277e5b7096765',
            'Poi395_4th_C_uhf071.dat': 'f79e281976707db8b4682b0a80885b2d57163f6c33368816b50443027a5ff45f',
            'Poi395_4th_D.dat': 'b89a0cede344a0e4f5fa6d33d923939af08f1d1d4b0336a11c24891d10c414d1',
            'Poi395_4th_D_uhf071.dat': '6b555c195d2451e0ff52ec2ba68f0c57a0c153e51d97cc557a1e18b57904c6f0',
            'Poi395_4th_D_uhf1.dat': '216721d002a876b040e00814f7a0d8a9f9ff5068e77b1ecdc07867f66834e85e',
            'Poi395_4th_D_uhf10.dat': 'e4bf6d9e3c970c10484b61d024a14555bfb8b087721c8a601eeb7ca3f35b2510',
            'Poi395_4th_D_uhf2.dat': '62b53ee859d727054e238d02f1f44748307a5e57095a848674b5185cd74e8f17',
            'Poi395_4th_D_uhf5.dat': '4f3c861951d0cfb56370f29aa6cd6c81e16594aa2100a0dc54551eff7431a52d',
            'Poi395_4th_D_uhf7.dat': '99beca8d5bc09ab86a95033bbacbf4a44b5094b6188afba13ab02e1b7096d499',
            'Poi640_4th_B.dat': 'a5e045ce4952dd26c15cc924e39365af98f6ec5a5f0f5b55ea636f02d87c029f',
            'Poi640_4th_B_uhf071.dat': '75b0c2beec35a78e2b5a7278d55dba58213a8d76eeda04096264057e401a7af5',
        }),
    'hoyas': dict(
        title='Universitat Politecnica de Valencia (Hoyas group): thermal channel flow, Re_tau = 500 to 5000',
        page='https://personales.upv.es/serhocal/turbdata/poiseuille/',
        base='https://personales.upv.es/serhocal/turbdata/poiseuille/',
        folder='hoyas_thermal_channel',
        terms='"The data base may be used without notification to the author\'s laboratory, asuming that it has '
              'been properly cited" (header of every file). The whole database is one archive of 2.4 MB.',
        cite=['F. Alcantara-Avila, S. Hoyas & M. J. Perez-Quiles (2018), Int. J. Heat Mass Transfer 127, 349-361.',
              'F. Alcantara-Avila, S. Hoyas & M. J. Perez-Quiles (2021), J. Fluid Mech. 916, A29.',
              'F. Alcantara-Avila & S. Hoyas (2021), Int. J. Heat Mass Transfer 176.',
              'F. Lluesma-Rodriguez, S. Hoyas & M. J. Perez-Quiles (2018), Int. J. Heat Mass Transfer 122, '
              '983-992.',
              'F. Lluesma-Rodriguez, F. Alcantara-Avila, M. J. Perez-Quiles & S. Hoyas (2021), Mathematics 9, '
              '756 (method).'],
        files={
            'Database.zip': '6f682c4ab4f9e9d5a80927ebb6846d9dff5fbed1be45d5f7c700b4f3dc6be9a1',
        }),
    'rome': dict(
        title='Sapienza University of Rome: passive scalars in turbulent channel flow, Re_tau = 550 to 4000',
        page='http://newton.dma.uniroma1.it/scalars/',
        base='http://newton.dma.uniroma1.it/scalars/stat/',
        folder='rome_scalars',
        terms='"If you use these data, please cite" the article below (database page).',
        cite=['S. Pirozzoli, M. Bernardini & P. Orlandi (2016), J. Fluid Mech. 788, 614-639.'],
        files={
            'RE550/profiles_fluid.dat': '54e66f308caeacd5ecc3a295ab371f68f5ebc1f4f7817fd87f6b379b7de6cb3f',
            'RE550/profiles_scalar_B.dat': '9942dba2691a7dbbb6a463aa1e8c0cd36d371f261fe4862ad910b9e81ea1d188',
            'RE1000/profiles_fluid.dat': 'bbe01c2022d05a8a6cdcc0edce9ceba35f5a7838bf41b63f19e1eafb6b2714b8',
            'RE1000/profiles_scalar_B.dat': '74281679c4b6c33bfb3ab0806bd72eeb72431de00ad475f7206e7a38834c55a0',
            'RE2000/profiles_fluid.dat': '471514cc6524c4fe48bcdd631dfb2abe07d1d700c79072f2db725efaa4741ce9',
            'RE2000/profiles_scalar_B.dat': '394d4ab180282003707bdfa34db4ee2fa95b20432e68dc59e73d80fa1e10d042',
            'RE4000/profiles_fluid.dat': 'f344e46efa2f7491d9f863b263d66ad7473a43953439af088e1b26831e46e5b6',
            'RE4000/profiles_scalar_B.dat': 'd6f76ef6685b7be2ea3fe9b257d3417987de37d2e6de537865f9283839a2fdce',
        }),
    'lee_moser': dict(
        title='University of Texas at Austin: turbulent channel flow up to Re_tau = 5200',
        page='https://turbulence.oden.utexas.edu/channel2015/data/',
        base='https://turbulence.oden.utexas.edu/channel2015/data/',
        folder='lee_moser_2015',
        terms='The header of every file names the article below as its reference.',
        cite=['M. Lee & R. D. Moser (2015), J. Fluid Mech. 774, 395-415.'],
        files={
            'LM_Channel_0180_mean_prof.dat': 'a020248f04de754fa85ec6e22a94e0e57cfcb920fede39147dcb8aee420f2a65',
            'LM_Channel_0180_RSTE_k_prof.dat': '51fed05b3d0c3d2e42d91144dcc68836f5dc0f6fa1a6a5993f41db96429122e1',
            'LM_Channel_0180_RSTE_uu_prof.dat': '3149546d43c1e48aca4732b41e1ffcc6f1a336dcb89975d401b975cf0ec78c21',
            'LM_Channel_0180_RSTE_uv_prof.dat': '94005b594928bf1b2ccfde631a12ef888a82d38c2ae23e414299175fba56773c',
            'LM_Channel_0180_vel_fluc_prof.dat': 'b27326b6e8638f741287f32f366b6f583c4ecb887578a36f3e27be36e9efacdf',
            'LM_Channel_0550_RSTE_k_prof.dat': '1b8d65696b6647b9131cd7b033fb82076bcb831c72280d1c932c3c63d3ee0068',
            'LM_Channel_0550_RSTE_uu_prof.dat': 'dad0652278191b1347764e3f075c8941efea37ffe87446a08d32cada996d1a35',
            'LM_Channel_0550_RSTE_uv_prof.dat': '1bfac48be072865ae26ade3dd7e79e92ad0e67e052b880a35ecd101df07645de',
            'LM_Channel_0550_vel_fluc_prof.dat': '5f5aa9f476525388897235794b1e8eaac3e67dce868392ee6e01a48d651f2d12',
            'LM_Channel_1000_RSTE_k_prof.dat': '132dfaeea001b9d135f85a63eccf890328d25ce797dce19f2e5c2889085d2fd8',
            'LM_Channel_1000_RSTE_uu_prof.dat': '6293156a4384bfbf0dd393e6c8d8db3b982c6f778682003704faaeda7c6f4ec9',
            'LM_Channel_1000_RSTE_uv_prof.dat': 'bd7710e5bf742b9eeba82b1b46b441c02901ce5d58d8f70a77fafb83cb593298',
            'LM_Channel_1000_vel_fluc_prof.dat': '49af700da7b044dd9559b807dfe0bfbea0a74b74c9369acf06b716ec7e339f14',
            'LM_Channel_2000_RSTE_k_prof.dat': 'e15fae9a4b2e6e56ec307b5cc52492209221d037429f820f068451d79673527e',
            'LM_Channel_2000_RSTE_uu_prof.dat': 'af1b8c3ca8f568d24be59b2d2f55645fa3731ad62bb99ad258d46c047363a357',
            'LM_Channel_2000_RSTE_uv_prof.dat': '1f5afa6d3a0cf1672db65a65057f72feccba1099fcd4e91ba14258261ece4631',
            'LM_Channel_2000_vel_fluc_prof.dat': '47fff705bd69c7337d9105fd96cee5837688a989d264a89987d03b7a4c73346f',
            'LM_Channel_5200_RSTE_k_prof.dat': 'f86f7402c64436ccb60aaa8b0dadbf98d8fb8897a1fd40a36122e1e0908bda10',
            'LM_Channel_5200_RSTE_uu_prof.dat': '24187f54c06371658ef65364938a83b868a8b5ad65d4c4dbd896a5ef424a56a5',
            'LM_Channel_5200_RSTE_uv_prof.dat': 'abb1db0b32f51ce5659ad4f747650605d025151d7e55bd20c2cffaa18922da08',
            'LM_Channel_5200_vel_fluc_prof.dat': 'bafc4ee4ec4c37e268ece0a81162f9fa2e934e980cd2710629bb42b8218ae227',
        }),
    'kasagi': dict(
        title='University of Tokyo (Kasagi laboratory, THTLAB): turbulent channel flow with heat transfer, '
              'Re_tau = 150, Pr = 0.71',
        page='https://thtlab.jp/DNS/dns_database.html',
        base='https://thtlab.jp/DNS/',
        folder='kasagi_thtlab',
        terms='"All rights are reserved by the computors of each data base. No part of the data described herein may '
              'be represented or otherwise used in any form without fully referring to this data base and the '
              'literature cited at the end of the data base." (every file)',
        cite=['N. Kasagi, Y. Tomita & A. Kuroda (1992), ASME J. Heat Transfer 114, 598-606.',
              'A. Kuroda, N. Kasagi & M. Hirata (1990), in Proc. Int. Symp. on Computational Fluid Dynamics, '
              'pp. 1174-1179.'],
        files={
            'CH122_PG.WL1': '71907ec539d38ebfefe6f950e9e69c391259f39da20ec5d04f99ee5f7b5c8dc4',
            'CH12__PG.WL1': 'dc0671746a9e4da24fb20af01038d78a35b36ba0762aef5728fe2fb75d4a6917',
        }),
    'moser_kim_mansour': dict(
        title='University of Texas at Austin: turbulent channel flow of Moser, Kim & Mansour, Re_tau = 395',
        page='https://turbulence.oden.utexas.edu/data/MKM/chan395/',
        base='https://turbulence.oden.utexas.edu/data/MKM/chan395/profiles/',
        folder='moser_kim_mansour_1999',
        terms='The header of every file names the article below as its reference.',
        cite=['R. D. Moser, J. Kim & N. N. Mansour (1999), Phys. Fluids 11, 943-945.'],
        files={
            'chan395.means': '211c6b8149cc7ef5cd20323716b47a45dd98cca55486a9554acfd4a7975d737a',
            'chan395.reystress': '2344d3862b269a35450d2efe7139f3c7ed0a94362c19395dd79937718c0e2c15',
        }),
}


class FetchError(RuntimeError):
    """A file could not be obtained in the version this repository was verified against."""


def reference_directory(directory=None):
    """Where the public data live: the argument, else $HEATFLUX_REFERENCE_DATA, else <repository>/reference_data."""
    if directory is not None:
        return Path(directory)
    return Path(os.environ.get('HEATFLUX_REFERENCE_DATA', ROOT / 'reference_data'))


def sha256_of(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b''):
            digest.update(chunk)
    return digest.hexdigest()


def _download(url):
    request = urllib.request.Request(url, headers={'User-Agent': CLIENT})
    last = None
    for trial in range(TRIALS):
        try:
            with urllib.request.urlopen(request, timeout=60) as response:
                return response.read()
        except (urllib.error.URLError, OSError) as error:        # includes HTTP errors and timeouts
            last = error
            time.sleep(2.0 * (trial + 1))
    raise FetchError(f'could not download {url}: {last}')


def manual_instructions(name, relative, target):
    d = DATABASES[name]
    return (f'  To stage this file by hand: open {d["page"]} in a browser, download\n'
            f'    {d["base"]}{relative}\n'
            f'  and save it as\n    {target}\n'
            f'  (expected SHA-256 {d["files"][relative]}).')


def fetch(name, files=None, directory=None, check_only=False, quiet=False):
    """Make the named files of one database available and return {relative name: path}.

    files: iterable of names relative to the database folder (default: every file the repository reads).
    Raises FetchError, with instructions for staging the file by hand, if a file cannot be downloaded or does not
    have the recorded digest.
    """
    d = DATABASES[name]
    folder = reference_directory(directory) / d['folder']
    say = (lambda *a: None) if quiet else (lambda *a: print(*a, flush=True))
    out = {}
    for relative in (list(files) if files is not None else list(d['files'])):
        expected = d['files'][relative]
        target = folder / relative
        if target.is_file() and sha256_of(target) == expected:
            say(f'  verified    {d["folder"]}/{relative}')
            out[relative] = target
            continue
        if check_only:
            state = 'has another checksum' if target.is_file() else 'is missing'
            raise FetchError(f'{target} {state}.\n' + manual_instructions(name, relative, target))
        try:
            payload = _download(d['base'] + relative)
        except FetchError as error:
            raise FetchError(f'{error}\n' + manual_instructions(name, relative, target)) from None
        actual = hashlib.sha256(payload).hexdigest()
        if actual != expected:
            raise FetchError(
                f'{d["base"]}{relative} was downloaded ({len(payload)} bytes) but its SHA-256 is\n    {actual}\n'
                f'  and not the recorded\n    {expected}.\n'
                '  Either the provider has changed the file or the server returned an error page instead of it.\n'
                '  The file was not kept. The results in this repository were computed from the recorded version;\n'
                f'  see {d["page"]} for notes on changes to the data.')
        target.parent.mkdir(parents=True, exist_ok=True)
        partial = target.with_name(target.name + '.part')
        partial.write_bytes(payload)
        partial.replace(target)
        say(f'  downloaded  {d["folder"]}/{relative}  ({len(payload)} bytes, checksum verified)')
        out[relative] = target
        time.sleep(0.2)                                          # be gentle with the providers' servers
    return out


def describe(name):
    d = DATABASES[name]
    lines = [f'{name}: {d["title"]}', f'  source page: {d["page"]}', f'  terms: {d["terms"]}', '  please cite:']
    return '\n'.join(lines + [f'    {c}' for c in d['cite']])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('databases', nargs='*', metavar='database',
                        help='any of: ' + ', '.join(DATABASES) + ' (default: all)')
    parser.add_argument('--directory', default=None, help='destination (default: reference_data in the repository, '
                                                          'or $HEATFLUX_REFERENCE_DATA)')
    parser.add_argument('--check', action='store_true', help='verify the files on disk without downloading')
    parser.add_argument('--list', action='store_true', help='list files, addresses and checksums, then stop')
    args = parser.parse_args(argv)
    unknown = [n for n in args.databases if n not in DATABASES]
    if unknown:
        parser.error('unknown database: ' + ', '.join(unknown))
    names = args.databases or list(DATABASES)
    if args.list:
        for name in names:
            print(describe(name))
            for relative, digest in DATABASES[name]['files'].items():
                print(f'  {digest}  {DATABASES[name]["base"]}{relative}')
            print()
        return 0
    print(f'destination: {reference_directory(args.directory)}\n')
    failed = []
    for name in names:
        print(describe(name))
        try:
            got = fetch(name, directory=args.directory, check_only=args.check)
            print(f'  {len(got)} file(s) present and verified\n')
        except FetchError as error:
            failed.append(name)
            print(f'\n  FAILED: {name}\n  {error}\n', file=sys.stderr)
    if failed:
        print('NOT COMPLETE. Could not obtain: ' + ', '.join(failed) + '. See the messages above; the analyses '
              'that read these databases will stop until the files are in place.', file=sys.stderr)
        return 1
    print('All requested files are present and match the recorded checksums.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
