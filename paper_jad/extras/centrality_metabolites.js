const fs = require('fs');
const cytoscape = require('cytoscape');

// Percentis independentes
const Q_MET = Number(process.argv[2] || 80);
const Q_TARGET = Number(process.argv[3] || 80);

for (const q of [Q_MET, Q_TARGET]) {
    if (!Number.isFinite(q) || q < 0 || q > 100) {
        throw Error('Invalid percentile');
    }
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

const clean = x => String(x == null ? '' : x)
    .replace(/"/g, '').trim();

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

// Identificar metabólitos, alvos e MDD
const mets = cy.nodes().filter(
    n => n.data('type') === 'Metabolite'
);

const targets = cy.nodes().filter(
    n => n.data('type') === 'Gene'
);

const mdd = cy.nodes().filter(
    n => n.data('name') === 'MDD'
);

if (mdd.length !== 1 || !mets.length || !targets.length) {
    throw Error('Expected MDD, metabolites and targets');
}

// Calcular métricas na rede completa
console.log('Calculating centrality measures...');

const bet = cy.elements().betweennessCentrality();
const clo = cy.elements().closenessCentralityNormalized();
const dij = cy.elements().dijkstra(mdd, () => 1, false);

// Organizar resultados
function getRows(nodes, type) {

    return nodes.map(n => ({
        name: n.data('name'),
        id: n.id(),
        degree: n.degree(),
        betweenness: bet.betweenness(n) || 0,
        closeness: clo.closeness(n) || 0,
        distance_MDD: dij.distanceTo(n),

        interactions: n.connectedEdges()
            .connectedNodes()
            .filter(x => x.data('type') === type)
            .map(x => x.data('name'))
            .join('; ')
    }));
}

const metRows = getRows(mets, 'Gene');
const targetRows = getRows(targets, 'Metabolite');

// Função para calcular percentis
function percentile(values, p) {

    const s = [...values].sort((a, b) => a - b);
    const i = p / 100 * (s.length - 1);
    const l = Math.floor(i);
    const u = Math.ceil(i);

    return s[l] + (i - l) * (s[u] - s[l]);
}

const metrics = [
    'degree',
    'betweenness',
    'closeness'
];

// Calcular limiares separadamente
function getThresholds(rows, Q) {

    return Object.fromEntries(
        metrics.map(k => [
            k,
            percentile(rows.map(r => r[k]), Q)
        ])
    );
}

// Verificar os três limiares
function applyThresholds(rows, thresholds) {

    for (const r of rows) {
        r.passes = metrics.every(
            k => r[k] >= thresholds[k]
        );
    }
}


// Exportar CSV
const csv = v => '"' + String(v).replace(/"/g, '""') + '"';

function save(path, records, type) {

    const columns = [
        'name',
        'id',
        'degree',
        'betweenness',
        'closeness',
        'distance_MDD',
        'interactions',
        'passes'
    ];

    const headers = [
        type === 'met' ? 'CID' : 'target',
        'id',
        'degree',
        'betweenness',
        'closeness',
        'distance_MDD',
        type === 'met' ? 'targets' : 'metabolites',
        'passes'
    ];

    records.sort((a, b) =>
        (a.distance_MDD === b.distance_MDD
            ? 0
            : a.distance_MDD - b.distance_MDD)
        || b.degree - a.degree
    );

    fs.writeFileSync(
        path,
        [
            headers.join(','),
            ...records.map(
                r => columns.map(k => csv(r[k])).join(',')
            )
        ].join('\n') + '\n'
    );
}

// Analisar uma comunidade
function analyzeCommunity(rows, file, output, type, Q) {

    const ids = new Set(
        fs.readFileSync(file, 'utf8')
            .split(/\r?\n/)
            .map(clean)
            .filter(Boolean)
    );

    const subset = rows.filter(r => ids.has(r.name));

    const missing = [...ids].filter(
        id => !subset.some(r => r.name === id)
    );

    if (missing.length) {
        console.warn(`${file}: unmatched IDs:`, missing);
    }

    if (!subset.length) {
        console.warn(`${file}: no matching nodes`);
        return;
    }

    // Calcular limiares dentro da comunidade
    const thresholds = getThresholds(subset, Q);

    // Aplicar limiares intracomunitários
    applyThresholds(subset, thresholds);

    const selected = subset.filter(r => r.passes);

    save(output, selected, type);

    console.log(`\n${file}`);
    console.log('Percentile:', Q);
    console.log('Community thresholds:', thresholds);
    console.log(
        `${selected.length}/${subset.length} selected`
    );
}

console.log('\nTotal metabolites:', metRows.length);
console.log('Total targets:', targetRows.length);

// Analisar comunidades 1 e 4
for (const c of [1, 4]) {

    analyzeCommunity(
        metRows,
        `mets_c${c}.txt`,
        `centrality_c${c}_local_p${Q_MET}.csv`,
        'met',
        Q_MET
    );

    // analyzeCommunity(
    //     targetRows,
    //     `targets_c${c}.txt`,
    //     `centrality_targets_c${c}_local_p${Q_TARGET}.csv`,
    //     'target',
    //     Q_TARGET
    // );
}

cy.destroy();