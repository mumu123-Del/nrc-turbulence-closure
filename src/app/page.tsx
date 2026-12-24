import TurbulenceLab from '@/modules/turbulence/TurbulenceLab';

const DOCS = 'https://github.com/mumu123-Del/nrc-turbulence-closure/blob/HEAD/docs/turbulence.md';

export default function Page() {
  return <TurbulenceLab links={[{ href: DOCS, label: '推导与检验' }]} />;
}
