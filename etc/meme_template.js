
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
    bhead = tbody.insertRow(tbody.rows.length);
    add_text_cell(bhead, "" + (i+1) + ".");
    add_cell(bhead, make_logo(alphabet, pspm));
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
