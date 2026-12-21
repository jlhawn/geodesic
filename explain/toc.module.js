function headingLabel(heading) {
  const link = heading.querySelector('a');
  if (link) return link.textContent.trim();
  const clone = heading.cloneNode(true);
  for (const el of clone.querySelectorAll('.tex')) el.remove();
  return clone.textContent.trim();
}

function buildList(headings) {
  const ul = document.createElement('ul');
  const links = new Map();
  for (const h of headings) {
    const li = document.createElement('li');
    if (h.tagName === 'H3') li.className = 'sub';
    const a = document.createElement('a');
    a.href = `#${h.id}`;
    a.textContent = headingLabel(h);
    li.append(a);
    ul.append(li);
    links.set(h.id, a);
  }
  return { ul, links };
}

export function mountToc(root = document) {
  const article = root.querySelector('article');
  if (!article || root.querySelector('aside.toc')) return;
  const headings = [...article.querySelectorAll('h2[id], h3[id]')];
  if (headings.length < 2) return;

  const aside = document.createElement('aside');
  aside.className = 'toc';
  aside.setAttribute('aria-label', 'On this page');
  const title = document.createElement('div');
  title.className = 'toc-title';
  title.textContent = 'On this page';
  const { ul, links } = buildList(headings);
  aside.append(title, ul);
  document.body.append(aside);

  const nav = article.querySelector('nav.parts');
  if (nav) {
    const details = document.createElement('details');
    details.className = 'toc-inline';
    const summary = document.createElement('summary');
    summary.textContent = 'On this page';
    const { ul: mobileUl } = buildList(headings);
    details.append(summary, mobileUl);
    nav.insertAdjacentElement('afterend', details);
  }

  let activeId = null;
  function setActive(id) {
    if (id === activeId) return;
    if (activeId && links.has(activeId)) {
      const prev = links.get(activeId);
      prev.classList.remove('active');
      prev.removeAttribute('aria-current');
    }
    activeId = id;
    if (id && links.has(id)) {
      const cur = links.get(id);
      cur.classList.add('active');
      cur.setAttribute('aria-current', 'location');
      cur.scrollIntoView({ block: 'nearest' });
    }
  }

  let ticking = false;
  function updateActive() {
    ticking = false;
    const cutoff = 110;
    let current = headings[0].id;
    for (const h of headings) {
      if (h.getBoundingClientRect().top <= cutoff) current = h.id;
      else break;
    }
    if (scrollY + innerHeight >= document.documentElement.scrollHeight - 4) {
      current = headings[headings.length - 1].id;
    }
    setActive(current);
  }

  function onScroll() {
    if (!ticking) {
      ticking = true;
      requestAnimationFrame(updateActive);
    }
  }

  addEventListener('scroll', onScroll, { passive: true });
  addEventListener('resize', onScroll, { passive: true });
  addEventListener('hashchange', onScroll);
  updateActive();
}
