const fs = require('fs');
const cytoscape = require('cytoscape');


// Percentil (default = 80)
const Q = Number(process.argv[2] || 80);

if (!Number.isFinite(Q) || Q < 0 || Q > 100) {
    throw Error('Invalid percentile');
}

// Carregar a rede original
const data = JSON.parse(
    fs.readFileSync('../network/network.cyjs', 'utf8')
);

// Renomear metabólitos
const renameMap = {
    no7: "m4",
    no12: "m1",
    no13: "m2",
    no17: "m3",
    no3: "m5"
};

data.elements.nodes.forEach(node => {
    const oldName = node.data.name;

    if (renameMap[oldName]) {
        node.data.name = renameMap[oldName];
        node.data.shared_name = renameMap[oldName];
    }
});

const clean = x => String(x == null ? '' : x).replace(/"/g, '').trim();

for (const n of data.elements.nodes) {
    n.data.name = clean(n.data.name) || String(n.data.id);
    n.data.shared_name = clean(n.data.shared_name);
    n.data.type = clean(n.data.type) || 'Pathway';
}

const cy = cytoscape({
    headless: true,
    elements: [
        ...data.elements.nodes,
        ...data.elements.edges
    ]
});

cy.nodes().filter(n =>
    n.data('type') === 'Metabolite' &&
    n.data('name') === 'NA'
).remove();

// Identificar metabólitos e MDD
const mets = cy.nodes().filter(
    n => n.data('type') === 'Metabolite'
);

const mdd = cy.nodes().filter(
    n => n.data('name') === 'MDD'
);

if (mdd.length !== 1 || !mets.length) {
    throw Error('Expected one MDD node and at least one metabolite');
}

// Calcular métricas na rede completa
console.log('Calculating centrality measures...');

const bet = cy.elements().betweennessCentrality();
const clo = cy.elements().closenessCentralityNormalized();
const dij = cy.elements().dijkstra(mdd, () => 1, false);

// Organizar resultados
const rows = mets.map(n => ({
    CID: n.data('name'),
    id: n.id(),
    degree: n.degree(),
    betweenness: bet.betweenness(n) || 0,
    closeness: clo.closeness(n) || 0,
    distance_MDD: dij.distanceTo(n),
    targets: n.connectedEdges()
        .connectedNodes()
        .filter(x => x.data('type') === 'Gene')
        .map(x => x.data('name'))
        .join('; ')
}));

// Função para calcular percentis
function percentile(values, p) {
    const s = [...values].sort((a, b) => a - b);
    const i = p / 100 * (s.length - 1);
    const l = Math.floor(i);
    const u = Math.ceil(i);

    return s[l] + (i - l) * (s[u] - s[l]);
}

// Calcular limiares globais
const metrics = [
    'degree',
    'betweenness',
    'closeness'
];

const thresholds = Object.fromEntries(
    metrics.map(k => [
        k,
        percentile(rows.map(r => r[k]), Q)
    ])
);

// Selecionar metabólitos que passam nos três limiares
for (const r of rows) {
    r.passes = metrics.every(
        k => r[k] >= thresholds[k]
    );
}

// Colunas do CSV
const columns = [
    'CID',
    'id',
    'degree',
    'betweenness',
    'closeness',
    'distance_MDD',
    'targets',
    'passes'
];

const csv = v => '"' + String(v).replace(/"/g, '""') + '"';

// Ordenar e exportar
function save(path, records) {

    // Distância crescente e degree decrescente
    records.sort((a, b) =>
        (a.distance_MDD === b.distance_MDD
            ? 0
            : a.distance_MDD - b.distance_MDD)
        || b.degree - a.degree
    );

    fs.writeFileSync(
        path,
        [
            columns.join(','),
            ...records.map(
                r => columns.map(k => csv(r[k])).join(',')
            )
        ].join('\n') + '\n'
    );
}

console.log('Global thresholds:', thresholds);
console.log('Total metabolites:', rows.length);

// Analisar comunidades 1 e 4
for (const c of [1, 4]) {

    const ids = new Set(
        fs.readFileSync(`mets_c${c}.txt`, 'utf8')
            .split(/\r?\n/)
            .map(clean)
            .filter(Boolean)
    );

    const subset = rows.filter(r => ids.has(r.CID));

    // Verificar IDs não encontrados
    const missing = [...ids].filter(
        id => !subset.some(r => r.CID === id)
    );

    if (missing.length) {
        console.warn(`C${c}: unmatched IDs:`, missing);
    }

    // Filtrar pelo percentil
    const selected = subset.filter(r => r.passes);

    // Exportar todos os metabólitos da comunidade
    //save(`centrality_c${c}_all.csv`, subset);

    // Exportar apenas os selecionados
    save(`centrality_c${c}_p${Q}.csv`, selected);

    console.log(
        `C${c}: ${selected.length}/${subset.length} selected`
    );
}

cy.destroy();