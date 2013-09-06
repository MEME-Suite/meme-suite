
function register_component(name, component) {

}

function on_page_show() {
  update_compare();
  $("max_region").disabled = !$("use_max_region").checked;
}

function on_form_submit() {
  return check();
}

function on_form_reset() {
  setTimeout(on_page_show, 50);
  return true;
}

function on_ch_background() {
  if (window.File && window.FileReader && window.FileList) {
    var input = $("background");
    if (input.files.length == 1) {
      reader = new FileReader();
      reader.onload = function(evt) {
        evt = evt || window.event;
        var info = validate_background(evt.target.result);
        if (!info.ok) {
          alert("Background file is not valid. " + 
              "Reason: " + info.reason + " on line " + info.line);
          input.value = ""; 
        } else if (info.alphabet.toUpperCase() != "ACGT") {
          alert("Background file is not valid. " + 
              "Reason: alphabet is not DNA");
          input.value = "";
        }
      };
      reader.readAsText(input.files[0]);
    }
  }
}

function update_compare() {
  $('compare_sequences_area').style.display = ($('compare_on').checked ? 'block' : 'none');
}

function check() {
  return options_check();
}

function options_check() {
  var min_score, use_max_region, max_region, evalue_threshold;
  min_score = +$("min_score").value;
  if (typeof min_score !== "number" || isNaN(min_score)) {
    alert('Please input a number for the minimum score threshold. ' +
        'A typical value would be "5" (without the quotes).\n');
    return false;
  }
  use_max_region = $("use_max_region").checked;
  if (use_max_region) {
    max_region = +$("max_region").value;
    if (typeof max_region !== "number" || isNaN(max_region) || max_region <= 0) {
      alert('Please input a whole number \u2265 1 for the maximum bin size. ' +
          'A typical value would be "200" (without the quotes).\n');
      return false;
    }
  }
  evalue_threshold = +$("evalue_threshold").value;
  if (typeof evalue_threshold !== "number" || isNaN(evalue_threshold) || evalue_threshold <= 0) {
    alert('Please input a number > 0 for the E-value threshold. ' +
        'A typical value would be "10" (without the quotes).\n');
    return false;
  }
  return true;
}

function options_changed() {
  if ($("background").value != "") return true;
  if (!$("strands_both").checked) return true;
  if (!/^\s*5\s*$/.test($("min_score").value)) return true;
  if ($("opt_score").checked) return true;
  if ($("use_max_region").checked) return true;
  if (!/^\s*10\s*$/.test($("evalue_threshold").value)) return true;
  if (!$("store_ids").checked) return true;
  return false;
}

function options_reset(evt) {
  stop_evt(evt);
  if (!options_changed()) return;
  if (!confirm("Reset the advanced options to the defaults?")) return;
  //reset options
  $("background").value = "";
  $("strands_both").checked = true;
  $("min_score").value = 5;
  $("opt_score").checked = false;
  $("use_max_region").checked = false;
  $("max_region").disabled = true;
  $("max_region").value = 200;
  $("evalue_threshold").value = 10;
  $("store_ids").checked = true;
}
