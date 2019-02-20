var sort_table = {
  "regulatory_link": [
    {"name": "Adjusted Score", "fn": sort_adjusted_score, "priority": 2, "pair": "adjusted_score"},
    {"name": "Score", "fn": sort_score, "priority": 1, "pair": "adjusted_score"},
    {"name": "Gene ID", "fn": sort_gene_id, "pair": "adjusted_score"},
    {"name": "Gene Name", "fn": sort_gene_name, "pair": "adjusted_score"},
    {"name": "TSS ID", "fn": sort_tss_id, "pair": "adjusted_score"},
    {"name": "RE Locus", "fn": sort_re_locus, "pair": "adjusted_score"},
    {"name": "Distance", "fn": sort_distance, "pair": "adjusted_score"},
    {"name": "Correlation Sign", "fn": sort_correlation_sign, "pair": "adjusted_score"},
  ],
};

//pre_load_setup();

/*
 * page_loaded
 *
 * Called when the page has loaded for the first time.
 */
function page_loaded() {
  first_load_setup();
  post_load_setup();
} // page_loaded

/*
 * page_loaded
 *
 * Called when a cached page is reshown.
 */
function page_shown(e) {
  if (e.persisted) post_load_setup();
} // page_shown

/*
 * first_load_setup
 *
 * Setup state that is dependent on everything having been loaded already.
 * On browsers which cache state this is only run once.
 */
function first_load_setup() {
} // first_load_setup

/*
 * post_load_setup
 *
 * Setup state that is dependent on everything having been loaded already.
 */
function post_load_setup() {
  "use strict";
  var tbl, i;

  $("filter_gene_id").disabled = !($("filter_on_gene_id").checked);
  $("filter_gene_name").disabled = !($("filter_on_gene_name").checked);
  $("filter_tss_id").disabled = !($("filter_on_tss_id").checked);
  $("filter_re_locus").disabled = !($("filter_on_re_locus").checked);
  $("filter_distance_ge").disabled = !($("filter_on_distance_ge").checked);
  $("filter_distance_le").disabled = !($("filter_on_distance_le").checked);
  $("filter_correlation_sign").disabled = !($("filter_on_correlation_sign").checked);
  $("filter_score").disabled = !($("filter_on_score").checked);
  $("filter_adjusted_score").disabled = !($("filter_on_adjusted_score").checked);

  tbl = $("regulatory_links");
  toggle_class(tbl, "hide_gene_id", !$("show_gene_id").checked);
  toggle_class(tbl, "hide_gene_name", !$("show_gene_name").checked);
  toggle_class(tbl, "hide_tss_id", !$("show_tss_id").checked);
  toggle_class(tbl, "hide_re_locus", !$("show_re_locus").checked);
  toggle_class(tbl, "hide_distance", !$("show_distance").checked);
  toggle_class(tbl, "hide_correlation_sign", !$("show_correlation_sign").checked);
  toggle_class(tbl, "hide_score", !$("show_score").checked);
  toggle_class(tbl, "hide_adjusted_score", !$("show_adjusted_score").checked);

  make_regulatory_links_table();
} // post_load_setup

/*
 * toggle_filter
 *
 * Called when the user clicks a checkbox
 * to enable/disable a filter option.
 */
function toggle_filter(chkbox, filter_id) {
  var filter = $(filter_id);
  filter.disabled = !(chkbox.checked);
  if (!filter.disabled) {
    filter.focus();
    if (filter.select) filter.select();
  }
} // toggle_filter

/*
 * toggle_column
 *
 * Adds or removes a class from the table displaying the
 * predicted regulatory links. This is primary used to set the visibility
 * of columns by using css rules. If the parameter 'show' is not passed
 * then the existence of the class will be toggled, otherwise it will be
 * included if show is false.
 */
function toggle_column(cls) {
  toggle_class($("regulatory_links"), cls);
} // toggle_column

function populate_sort_list (sellist, items) {
  var i, j, item, opt, priority, selected;
  priority = 0;
  selected = 0;
  for (i = 0, j = 0; i < items.length; i++) {
    item = items[i];
    if (typeof item["show"] === 'undefined' || item["show"]) {
      opt = document.createElement("option");
      opt.innerHTML = item["name"];
      opt.value = i;
      sellist.add(opt, null);
      if (typeof item["priority"] !== 'undefined' && item["priority"] > priority) {
        selected = j;
        priority = item["priority"];
      }
      j++;
    }
  }
  sellist.selectedIndex = selected;
} // populate_sort_list

function populate_sort_lists() {
  "use strict";
  var i, motif_sort, regulatory_link_sort_list;
  regulatory_link_sort = $("regulatory_link_sort");
  //try {regulatory_link_sort.removeEventListener("click", sync_sort_selection, false);} catch (e) {}
  for (i = regulatory_link_sort.options.length-1; i >= 0; i--) regulatory_link_sort.remove(i);
  regulatory_link_sort_list = sort_table["regulatory_link"];
  populate_sort_list(regulatory_link_sort, regulatory_link_sort_list);
  //sync_sort_selection();
  //regulatory_link_sort.addEventListener("click", sync_sort_selection, false);
  //regulatory_link_sort.addEventListener("change", sync_sort_selection, false);
} // populate sort lists

// Sort by increasing Gene ID, then by TSS ID, then RE.
function sort_gene_id(link1, link2) {
  var diff;
  diff = link1['gene_id'].localeCompare(link2['gene_id']);
  if (diff != 0) return diff;
  return sort_tss_id(link1, link2);
} // sort_gene_id

// Sort by increasing Gene Name, then by TSS ID, then RE.
function sort_gene_name(link1, link2) {
  var diff;
  diff = link1['gene_name'].localeCompare(link2['gene_name']);
  if (diff != 0) return diff;
  return sort_tss_id(link1, link2);
} // sort_gene_name

// Sort by increasing TSS ID, then RE.
function sort_tss_id(link1, link2) {
  var diff;
  diff = link1['tss'].localeCompare(link2['tss']);
  if (diff == 0) { 
    diff = link1['re_locus'].localeCompare(link2['re_locus']);
  }
  return diff;
} // sort_tss_id

// Sort by increasing RE, then by TSS ID.
function sort_re_locus(link1, link2) {
  var diff;
  diff = link1['re_locus'].localeCompare(link2['re_locus']);
  if (diff == 0) { 
    diff = link1['tss'].localeCompare(link2['tss']);
  }
  return diff;
} // 

// Sort by increasing distance, then TSS, then RE.
function sort_distance(link1, link2) {
  var diff;
  diff = link1['distance'] - link2['distance'];
  if (diff != 0) return diff;
  return sort_tss_id(link1, link2);
} // sort_distance

// Sort by correlation sign ("+" comes first), then TSS, then RE.
function sort_correlation_sign(link1, link2) {
  var diff;
  diff = link1['correlation_sign'].localeCompare(link2['correlation_sign']);
  if (diff != 0) return diff;
  return sort_tss_id(link1, link2);
} // sort_correlation_sign

// Sort by increasing adjusted_score, then score, then TSS, then RE.
function sort_adjusted_score(link1, link2) {
  var diff;
  diff = link1['adj_score'] - link2['adj_score'];
  if (diff != 0) return diff;
  diff = link1['score'] - link2['score'];
  if (diff != 0) return diff;
  return sort_tss_id(link1, link2);
} // sort_adjusted_score

// Sort by increasing score, then TSS, then RE.
function sort_score(link1, link2) {
  var diff;
  diff = link1['score'] - link2['score'];
  if (diff != 0) return diff;
  return sort_tss_id(link1, link2);
} // sort_score

function make_other_settings() {
} // make_other_settings

function make_regulatory_link_main_row() {
} // make_regulatory_link_main_row

function make_regulatory_links_table() {
} // make_regulatory_links_table
