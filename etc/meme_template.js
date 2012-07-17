
var DelayLogoTask = function(logo, canvas) {
  this.logo = logo;
  this.canvas = canvas;
};

DelayLogoTask.prototype.run = function () {
  draw_logo_on_canvas(this.logo, this.canvas, false);
};

function make_logo(alphabet, pspm, rc, offset, className) {
  if (rc) pspm = pspm.copy().reverse_complement(alphabet);
  var logo = new Logo(alphabet, "");
  logo.add_pspm(pspm, offset);
  var canvas = document.createElement('canvas');
  canvas.height = 90;
  canvas.width = 0;
  canvas.className = className;
  size_logo_on_canvas(logo, canvas, false);
  add_draw_task(canvas, new DelayLogoTask(logo, canvas));
  return canvas;
}

/*
 *
 */
function make_motifs() {
  var container, tbl, thead, tbody, rhead, rbody, motifs, i, motif, alphabet, pspm;
  container = $("motifs");
  container.innerHTML = ""; // clear content

  tbl = document.createElement("table");
  container.appendChild(tbl);
  
  thead = document.createElement("thead");
  tbl.appendChild(thead);
  tbody = document.createElement("tbody");
  tbl.appendChild(tbody);

  rhead = thead.insertRow(thead.rows.length);
  add_text_header_cell(rhead, "");
  add_text_header_cell(rhead, "Logo");
  add_text_header_cell(rhead, "E-value", "pop_ev");
  add_text_header_cell(rhead, "More", "pop_more");

  motifs = data["motifs"];
  alphabet = new Alphabet(data["alphabet"]["symbols"], data["alphabet"]["freqs"]);

  for (i = 0; i < motifs.length; i++) {
    motif = motifs[i];
    pspm = new Pspm(motif["pwm"]);
    rbody = tbody.insertRow(tbody.rows.length);
    add_text_cell(rbody, "" + (i+1) + ".");
    add_cell(rbody, make_logo(alphabet, pspm));
    add_text_cell(rbody, motif["evalue"]);
  }
}

function make_seq(alphabet, seq) {
  var i, letter, lbox, sbox;
  sbox = document.createElement("span");
  for (i = 0; i < seq.length; i++) {
    letter = seq.charAt(i);
    lbox = document.createElement("span");
    lbox.style.color = alphabet.get_colour(alphabet.get_index(letter));
    lbox.appendChild(document.createTextNode(letter));
    sbox.appendChild(lbox);
  }
  return sbox;
}

/*
 */
function make_sites() {
  "use strict";
  var container
  //var canvas, ctx, diagram, ruler;
  var tbl, thead, tbody, rhead, rbody;
  var sequences, sequence, motifs, motif, sites, site;
  var alphabet, i;
  container = $("sites");
  container.innerHTML = ""; // clear content

  tbl = document.createElement("table");
  container.appendChild(tbl);

  thead = document.createElement("thead");
  tbl.appendChild(thead);
  tbody = document.createElement("tbody");
  tbl.appendChild(tbody);

  rhead = thead.insertRow(thead.rows.length);
  add_text_header_cell(rhead, "Name");
  add_text_header_cell(rhead, "Strand");
  add_text_header_cell(rhead, "Start");
  add_text_header_cell(rhead, "p-value");
  add_text_header_cell(rhead, "");
  add_text_header_cell(rhead, "Sites");
  add_text_header_cell(rhead, "");

  alphabet = new Alphabet(data["alphabet"]["symbols"], data["alphabet"]["freqs"]);
  sequences = data["sequence_db"]["sequences"];
  motifs = data["motifs"];
  if (motifs.length > 0) {
    motif = motifs[0];
    sites = motif["sites"];
    for (i = 0; i < sites.length; i++) {
      site = sites[i];
      sequence = sequences[site["seq"]];

      rbody = tbody.insertRow(tbody.rows.length);
      add_text_cell(rbody, sequence["name"], "strand_name");
      add_text_cell(rbody, site["rc"] ? "-" : "+", "strand_side");
      add_text_cell(rbody, site["pos"] + 1, "strand_start");
      add_text_cell(rbody, site["pvalue"].toExponential(2), "strand_pvalue");
      add_text_cell(rbody, site["lflank"], "strand_lflank");
      add_cell(rbody, make_seq(alphabet, site["match"]), "strand_seq");
      add_text_cell(rbody, site["rflank"], "strand_rflank");
    }
  }
  

  
  /*
  ruler = document.createElement('div');
  container.appendChild(ruler);

  canvas = document.createElement('canvas');
  canvas.style.border = "1px solid black";
  canvas.width = ruler.clientWidth;
  canvas.height = 30;
  container.appendChild(canvas);

  diagram = make_diagram(data["sequence_db"]["sequences"], data["motifs"], [0], [3759]);

  ctx = canvas.getContext('2d');
  diagram.get_seq(0).draw_blocks(ctx, canvas.width, canvas.height, 
      500, Math.log(5.74e-05) / Math.LN10);
  */
}

function make_compressed_block_diagram() {
  "use strict";
  var i, container, canvas, ctx, ruler;
  var sequences, sequence, motifs, motif, sites, site;
  var line_top, line_length, block_left, block_length, max_len;
  container = $("blocks");

  ruler = document.createElement('div');
  container.appendChild(ruler);

  sequences = data["sequence_db"]["sequences"];
  max_len = 1;
  for (i = 0; i < sequences.length; i++) {
    sequence = sequences[i];
    if (sequence["length"] > max_len) {
      max_len = sequence["length"];
    }
  }
  motifs = data["motifs"];
  if (motifs.length > 0) {
    motif = motifs[0];
    sites = motif["sites"];

    canvas = document.createElement('canvas');
    canvas.width = ruler.clientWidth;
    canvas.height = (sites.length * 5) - 1;
    container.appendChild(canvas);

    ctx = canvas.getContext('2d');
    ctx.lineWidth = 3;

    for (i = 0; i < sites.length; i++) {
      site = sites[i];
      sequence = sequences[site["seq"]];
      line_top = 5*i + 2.5;
      line_length = canvas.width * (sequence["length"] / max_len);
      block_left = canvas.width * (site["pos"] / max_len);
      block_length = canvas.width * (motif["len"] / max_len);
      ctx.strokeStyle = "black";
      ctx.beginPath();
      ctx.moveTo(0, line_top);
      ctx.lineTo(line_length, line_top);
      ctx.stroke();
      ctx.strokeStyle = "red";
      ctx.beginPath();
      ctx.moveTo(block_left, line_top);
      ctx.lineTo(block_left + block_length, line_top);
      ctx.stroke();
    }
  }

  
}

/*
 * post_load_setup
 *
 * Run when the page has loaded, or been reloaded.
 */
function post_load_setup() {
  update_scroll_pad();
  make_motifs();
  make_sites();
  make_compressed_block_diagram();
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

function page_resized() {
  update_scroll_pad();

}
