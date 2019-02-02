pre_load_setup();
var ame_alphabet = new Alphabet(data.alphabet, data.background['frequencies']);

/*
 * name_from_source
 *
 * Makes a file name more human friendly to read.
 */
function name_from_source(source) {
  if (source == "-") {
    return "-"
  }
  //assume source is a file name
  var file = source.replace(/^.*\/([^\/]+)$/,"$1");
  var noext = file.replace(/\.[^\.]+$/, "");
  return noext.replace(/_/g, " ");
}

/*
 * pre_load_setup
 *
 *  Sets up initial variables which may be
 *  required for the HTML document creation.
 */
function pre_load_setup() {
  var seq_db = data['sequence_db'];
  if (!seq_db['name']) seq_db['name'] = name_from_source(seq_db['source']);
  // get the names of the motif databases
  var dbs = data['motif_dbs'];
  var motif_count = 0;
  for (var i = 0; i < dbs.length; i++) {
    var db = dbs[i];
    if (!db['name']) db['name'] = name_from_source(db['source']);
    motif_count += db['count'];
  }
  dbs['count'] = motif_count;
}

/*
 * page_loaded
 *
 * Called when the page has loaded for the first time.
 */
function page_loaded() {
  post_load_setup();
}

/*
 * page_loaded
 *
 * Called when a cached page is reshown.
 */
function page_shown(e) {
  if (e.persisted) post_load_setup();
}

/*
 * post_load_setup
 *
 * Setup state that is dependant on everything having been loaded already.
 */
function post_load_setup() {
  update_scroll_pad();
}

/*
 * add_cell
 *
 * Add a cell to the table row.
 */
function add_cell(row, node, cls) {
  var cell = row.insertCell(row.cells.length);
  if (node) cell.appendChild(node);
  if (cls) cell.className = cls;
}

/*
 * add_text_cell
 *
 * Add a text cell to the table row.
 */
function add_text_cell(row, text, cls) {
  var node = null;
  if (text) node = document.createTextNode(text);
  add_cell(row, node, cls);
}

function toExp(num, prec) {
  if (typeof(num) === "number") return num.toExponential(prec);
  return "";
}

/*
 * make_results_table
 *
 * Add the results to the results table.
 */
function make_results_table() {
  // clear the table and add the items
  var tbl = $("results");
  // If the partition is fixed, the number of positives doesn't change.
  if (data['options']['fix_partition']) {
    tbl.className += " no_pos no_neg no_p_thresh";
  }
  if (data['options']['pvalue_method'] == "Fisher's exact test") {
    // Fisher only shows the optimal score if the partition is fixed.
    if (! data['options']['fix_partition']) tbl.className += " no_tp_thresh";
  } else {
    // Non-fisher methods only use the positive sequences.
    tbl.className += " no_neg"
    // Non-fisher methods don't classify the sequences.
    tbl.className += " no_tp_fp";
    // Non-fisher methods don't show a score threshold.
    tbl.className += " no_tp_thresh";
  }
  if (data['options']['pvalue_method'] == "Spearman's correlation coefficient") { 
    tbl.className += " spearman";
  } else if (data['options']['pvalue_method'] == "linear regression") { 
    tbl.className += " linreg";
  } else {
    tbl.className += " other";
  }
  var tbody = tbl.tBodies[0];
  while (tbody.rows.length > 0) {
    tbody.deleteRow(0);
  }
  var motif_dbs = data['motif_dbs'];
  var motifs = data['motifs'];
  // add the new rows to the table
  for (var i = 0; i < motifs.length; i++) {
    var motif = motifs[i];
    var row = tbody.insertRow(tbody.rows.length);
    row.id = "db_" + motif['db'] + "_motif_" + motif['id'];
    row['motif'] = motif;
    var canvas = document.createElement('canvas');
    var pspm = new Pspm(motif['pwm'], motif['id'], 0, 0, 
	motif['motif_nsites'], motif['motif_evalue']);
    var logo = logo_1(ame_alphabet, '', pspm);
    draw_logo_on_canvas(logo, canvas, false, 0.5);
    add_cell(row, canvas, 'col_logo');
    add_text_cell(row, motif_dbs[motif['db']]['name'], 'col_db');
    add_cell(row, make_link(motif['id'], motif['url']), 'col_id');
    add_text_cell(row, motif['alt'], 'col_name');
    add_text_cell(row, motif['corrected_pvalue'], 'col_corrected_pvalue');
    add_text_cell(row, motif['evalue'], 'col_evalue');
    add_text_cell(row, (motif['positive_thresh']).toFixed(2), 'col_p_thresh');
    add_text_cell(row, motif['pos'].toFixed(0), 'col_pos');
    add_text_cell(row, motif['neg'].toFixed(0), 'col_neg');
    add_text_cell(row, (motif['true_positive_thresh']).toFixed(2), 'col_tp_thresh');
    add_text_cell(row, motif['tp'].toFixed(0) + ' (' + (motif['pos']!=0 ? (100*motif['tp']/motif['pos']).toFixed(1) : '0') + "%)", 'col_tp');
    add_text_cell(row, motif['fp'].toFixed(0) + ' (' + (motif['neg']!=0 ? (100*motif['fp']/motif['neg']).toFixed(1) : '0') + "%)", 'col_fp');
    add_text_cell(row, toExp(motif['pearsons_rho'], 2), 'col_pearsons_rho');
    add_text_cell(row, toExp(motif['spearmans_rho'], 2), 'col_spearmans_rho');
    add_text_cell(row, toExp(motif['mean_square_error'], 2), 'col_mean_square_error');
    add_text_cell(row, toExp(motif['m'], 2), 'col_m');
    add_text_cell(row, toExp(motif['b'], 2), 'col_b');
  }
}

function make_other_settings() {
  $("opt_algorithm").textContent = data.options.algorithm;
  $("opt_psm_type").textContent = data.options.psm_type ? data.options.psm_type : "N/A";
  $("opt_sequence_column").textContent = data.options.sequence_column ? "'" + data.options.sequence_column + "'" : "N/A";
  $("opt_filetype").textContent = data.options.filetype ? data.options.filetype : "N/A";
  $("opt_width").textContent = data.options.width;
  $("opt_seed").textContent = data.options.seed;
  $("opt_db_background").textContent = data.options.db_background ? "extracted from protein database" : "shuffled versions of foreground peptides";
  $("opt_protein_database").textContent = data.options.protein_database ? data.options.protein_database : "N/A";
  $("opt_filter").textContent = data.options.filter ? 
    "'" + data.options.filter.filter_field + "' " + 
    data.options.filter.filter_type + " " + 
    data.options.filter.filter_threshold 
    : "no";
  $("opt_remove_unknowns").textContent = data.options.remove_unknowns ? "yes" : "no";
  $("opt_eliminate_repeats").textContent = data.options.eliminate_repeat_width != 0 ? 
    "yes, if their " + data.options.eliminate_repeat_width + " central residues match" : "no";
  $("opt_min_occurrences").textContent = data.options.min_occurrences;
  $("opt_single_motif_per_mass").textContent = data.options.single_motif_per_mass ? "yes" : "no";
  $("opt_hash_fasta_width").textContent = data.options.protein_database ? 
    (data.options.hash_fasta_width != 0 ?
    "yes, with hashing on " + data.options.hash_fasta_width + "-mers" : "no") : "N/A";
  $("opt_score_threshold").textContent = data.options.algorithm == "motif-x" ? data.options.score_threshold : "N/A";
  $("opt_modl_options").textContent = data.options.algorithm == "modl" ? 
    "max motifs: " + data.options.max_motifs +
    " max iterations: " + data.options.max_iterations +
    " max no decrease: " + data.options.max_no_decrease
    : "N/A";
  
  //$("opt_strands").textContent = data.options.norc ? (data.options.sep ? "scan with complementary motifs, too" : "scan given strands only") : "scan both strands if alphabet is complementable";
  //$("opt_flip").textContent = data.options.flip ? "'reflected' around sequence centers" : "same as for positive strand";
  //$("opt_noseq").textContent = data.options.noseq ? "No" : "Yes";
} // make_other_settings
