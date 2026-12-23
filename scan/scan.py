#!/usr/bin/env python3
"""Searches INSPIRE, arXiv and Europe PMC for papers on every link of the chain.

  python3 scan/scan.py --since 2026-12-23         what is new since that date and not in papers.csv yet
  python3 scan/scan.py --since 2026-12-23 --add   same, and adds them to papers.csv
  python3 scan/scan.py --since 2026-12-23 --link 4    only the searches for link 4

The searches are in searches.tsv, one per line: source, link, query. Titles only: read the abstracts at the source.
A full run takes about 10 minutes, because each site limits how fast it can be asked.
"""
import argparse
import csv
import os
import re
import sys
import time
import xml.etree.ElementTree as ET

import requests

HERE = os.path.dirname(os.path.abspath(__file__))
S = requests.Session()
S.headers['User-Agent'] = 'literature-scan/1.0 (personal research)'
clean = lambda t: re.sub(r'\s+', ' ', re.sub('<[^>]+>', '', t or '')).strip()


def get(url, **params):
    for wait in (3, 8, 20, 0):
        try:
            r = S.get(url, params=params, timeout=90)
            if r.status_code != 429:
                r.raise_for_status()
                return r
        except requests.RequestException as e:
            print('  retrying:', str(e)[:100], file=sys.stderr)
        time.sleep(wait)
    return None


def inspire(q, since):
    r = get('https://inspirehep.net/api/literature', q=q, sort='mostrecent', size=100,
            fields='titles.title,citation_count,arxiv_eprints.value,earliest_date,first_author.full_name,control_number')
    time.sleep(.5)
    for h in r.json()['hits']['hits'] if r is not None else []:
        m = h['metadata']
        ax = (m.get('arxiv_eprints') or [{}])[0].get('value')
        yield ('arXiv:'+ax if ax else f"insp:{m.get('control_number')}", m.get('earliest_date', ''),
               (m.get('first_author') or {}).get('full_name', ''), clean(m['titles'][0]['title']), m.get('citation_count') or 0)


def arxiv(q, since):
    r = get('https://export.arxiv.org/api/query', search_query=q, max_results=100, sortBy='submittedDate', sortOrder='descending')
    time.sleep(3.1)
    ns = {'a': 'http://www.w3.org/2005/Atom'}
    for e in ET.fromstring(r.content).findall('a:entry', ns) if r is not None else []:
        i = re.sub(r'v\d+$', '', e.find('a:id', ns).text.split('/abs/')[-1])
        yield 'arXiv:'+i, e.find('a:published', ns).text[:10], e.find('a:author/a:name', ns).text or '', clean(e.find('a:title', ns).text), 0


def europepmc(q, since):
    r = get('https://www.ebi.ac.uk/europepmc/webservices/rest/search', query=f'{q} AND (SRC:MED OR SRC:PPR) AND (FIRST_PDATE:[{since} TO 3000-01-01])',
            format='json', pageSize=200, resultType='lite')
    time.sleep(.5)
    for x in r.json()['resultList']['result'] if r is not None else []:
        yield ('doi:'+x['doi'] if x.get('doi') else 'pmid:'+x['id'], x.get('firstPublicationDate', ''),
               (x.get('authorString') or '').split(',')[0], clean(x.get('title')), x.get('citedByCount') or 0)


def url(i):
    kind, v = i.split(':', 1)
    return {'arXiv': 'https://arxiv.org/abs/', 'doi': 'https://doi.org/', 'insp': 'https://inspirehep.net/literature/', 'pmid': 'https://pubmed.ncbi.nlm.nih.gov/'}[kind]+v


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--since', required=True, help='YYYY-MM-DD')
    ap.add_argument('--link', help='only searches for this link number')
    ap.add_argument('--add', action='store_true', help='add what is new to papers.csv')
    a = ap.parse_args()
    if not re.fullmatch(r'\d{4}-\d{2}-\d{2}', a.since):
        ap.error('--since needs a date like 2026-12-23')
    path = os.path.join(HERE, 'papers.csv')
    with open(path, newline='') as f:
        have = list(csv.DictReader(f))
    known = {r['id'] for r in have}
    with open(os.path.join(HERE, 'searches.tsv')) as f:
        todo = [ln.rstrip('\n').split('\t') for ln in f][1:]
    if a.link:
        todo = [t for t in todo if t[1].split()[0] == a.link]
    if not todo:
        sys.exit('No searches for that link.')
    new, links = {}, {}
    for k, (source, link, q) in enumerate(todo, 1):
        print(f'\r{k}/{len(todo)} searches, {len(new)} new papers', end='', file=sys.stderr, flush=True)
        for i, date, author, title, cites in {'inspire': inspire, 'arxiv': arxiv, 'europepmc': europepmc}[source](q, a.since):
            if date >= a.since and i not in known:
                new[i] = dict(id=i, date=date, first_author=author, title=title, citations=cites)
                links.setdefault(i, set()).add(link.split()[0])
    print(file=sys.stderr)
    for i in new:
        new[i]['links'] = ' '.join(sorted(links[i], key=int))
    out = sorted(new.values(), key=lambda r: (-len(r['links'].split()), r['date']), reverse=False)
    for r in out:
        print(f"{r['date']}  links {r['links']:8s} {r['first_author'][:22]:22s}  {r['title'][:110]}  {url(r['id'])}")
    print(f'{len(out)} papers since {a.since} that are not in papers.csv')
    if a.add and out:
        rows = sorted(have+out, key=lambda r: r['date'], reverse=True)
        with open(path, 'w', newline='') as f:
            w = csv.DictWriter(f, ['id', 'date', 'first_author', 'title', 'citations', 'links'], lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
        print(f'papers.csv now lists {len(rows)}')


if __name__ == '__main__':
    main()
