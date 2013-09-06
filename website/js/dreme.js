
function register_component(name, component) {

}

function options_changed() {
  if (!/^\s*0\.05\s*$/.test($("ethresh").value)) return true;
  if ($("nmotifs_enable").checked) return true;
  if ($("norc").checked) return true;
  return false;
}

function options_reset(evt) {
  stop_evt(evt);
  if (!options_changed()) return;
  if (!confirm("Reset the advanced options to the defaults?")) return;
  $("ethresh").value = 0.05;
  $("nmotifs_enable").checked = false;
  $("nmotifs").value = 10;
  $("nmotifs").disabled = true;
  $("norc").checked = false;
}

function options_check() {
  var evalue = +($('ethresh').value);
  var nmotifs_enabled = $('nmotifs_enable').checked;
  var nmotifs = +($('nmotifs').value)
  if (typeof evalue !== "number" || isNaN(evalue) || evalue <= 0) {
    alert('Please input a number > 0 for the E-value threshold. ' +
        'A typical value would be "0.05" (without the quotes).\n');
    return false;
  }
  if (nmotifs_enabled && (typeof nmotifs !== "number" || isNaN(nmotifs) || nmotifs < 1)) {
    alert('Please input a whole number \u2265 1 for the motif count. ' +
        'A typical value would be 10.\n');
    return false;
  }
  return true;
}

function check() {
  "use strict";
  return options_check();
}

function on_page_show() {
  $("nmotifs").disabled = !$("nmotifs_enable").checked;
  $('discr_sequences_area').style.display = ($('discr_on').checked ? 'block' : 'none');

}

function on_form_submit() {
  return check();
}

function on_ch_discr() {
  $('discr_sequences_area').style.display = ($('discr_on').checked ? 'block' : 'none');
}
