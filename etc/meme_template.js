
/*
 *
 */
function make_motifs() {
  var container, tbl, thead, tbody, rhead, rbody, motifs, i, motif, alphabet;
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
  alphabet = new Alphabet(data["alphabet"]["type"], data["alphabet"]["freqs"]);

  for (i = 0; i < motifs.length; i++) {
    motif = motifs[i];
    bhead = tbody.insertRow(tbody.rows.length);
    add_text_cell(bhead, i);
    add_cell(bhead, make_logo(alphabet, motif));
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
