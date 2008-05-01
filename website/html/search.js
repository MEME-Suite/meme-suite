function check(form) {

  var email = form.address.value;

  if(!email) {
    alert("Please fill in the \"e-mail address\" field.");
    return false;
  }
  return true;

}

function isSearchMethodChecked() {
  for (i = 0; i < document.forms[0].search_methods.length; i++) {
    if (document.forms[0].search_methods[i].checked) {
      return true;
    }
  }
  return false;
}

function isSequenceDatabaseSet() {
  if ((document.forms[0].sequence_source[0] && document.forms[0].upload_db.value) 
    || (document.forms[0].sequence_source[1] && document.forms[0].database.value)){
    return true;
  }
  else {
    return false;
  }
}

function getStage() {

  var stage;
  if(!isSearchMethodChecked()) {
    stage = 1;
  }
  else if (!document.forms[0].motifs.value) {
    stage = 2;
  }
  else if (!isSequenceDatabaseSet()) {
    stage = 3;
  }
  else if (!document.forms[0].address.value) {
    stage = 4;
  }
  else {
    stage = 5;
  }

  return stage;
}

function setStage(i) {
  switch(i) {
    case 1:
      document.getElementById('submit').style.display = "None";
      document.getElementById('step1').style.display = "list-item";
      document.getElementById('step2').style.display = "None";
      document.getElementById('step3').style.display = "None";
      document.getElementById('step4').style.display = "None";
      document.getElementById('step5').style.display = "None";
      document.getElementById('progress_step1').style.color = "red";
      document.getElementById('progress_line1').style.background = "gray";
      document.getElementById('progress_step2').style.color = "gray";
      document.getElementById('progress_line2').style.background = "gray";
      document.getElementById('progress_step3').style.color = "gray";
      document.getElementById('progress_line3').style.background= "gray";
      document.getElementById('progress_step4').style.color = "gray";
      document.getElementById('progress_line4').style.background= "gray";
      break;
    case 2:
      document.getElementById('submit').style.display = "None";
      document.getElementById('step1').style.display = "list-item";
      document.getElementById('step2').style.display = "list-item";
      document.getElementById('step3').style.display = "None";
      document.getElementById('step4').style.display = "None";
      document.getElementById('step5').style.display = "None";
      document.getElementById('progress_step1').style.color = "black";
      document.getElementById('progress_line1').style.background = "#02656A";
      document.getElementById('progress_step2').style.color = "red";
      document.getElementById('progress_line2').color = "gray";
      document.getElementById('progress_step3').style.color = "gray";
      document.getElementById('progress_line3').color = "gray";
      document.getElementById('progress_step4').style.color = "gray";
      break;
    case 3:
      document.getElementById('submit').style.display = "None";
      document.getElementById('step1').style.display = "list-item";
      document.getElementById('step2').style.display = "list-item";
      document.getElementById('step3').style.display = "list-item";
      document.getElementById('step4').style.display = "None";
      document.getElementById('step5').style.display = "None";
      document.getElementById('progress_step1').style.color = "black";
      document.getElementById('progress_line1').style.background = "#02656A";
      document.getElementById('progress_step2').style.color = "black";
      document.getElementById('progress_line2').style.background = "#02656A";
      document.getElementById('progress_step3').style.color = "red";
      document.getElementById('progress_line3').color = "gray";
      document.getElementById('progress_step4').style.color = "gray";
      if (document.forms[0].sequence_source[0].checked) {
        document.getElementById('uploaded_database').style.display = "inline";
        document.getElementById('supported_database').style.display = "None";
      }
      else if (document.forms[0].sequence_source[1].checked) {
        document.getElementById('uploaded_database').style.display = "None";
        document.getElementById('supported_database').style.display = "inline";
      }
      else {
        document.getElementById('uploaded_database').style.display = "None";
        document.getElementById('supported_database').style.display = "None";
      }
      break;
    case 4:
      document.getElementById('submit').style.display = "None";
      document.getElementById('step1').style.display = "list-item";
      document.getElementById('step2').style.display = "list-item";
      document.getElementById('step3').style.display = "list-item";
      document.getElementById('step4').style.display = "list-item";
      document.getElementById('step5').style.display = "list-item";
      document.getElementById('progress_step1').style.color = "black";
      document.getElementById('progress_line1').style.background = "#02656A";
      document.getElementById('progress_step2').style.color = "black";
      document.getElementById('progress_line2').style.background = "#02656A";
      document.getElementById('progress_step3').style.color = "black";
      document.getElementById('progress_line3').style.background = "#02656A";
      document.getElementById('progress_step4').style.color = "black";
      document.getElementById('progress_line4').style.background = "#02656A";
      document.getElementById('progress_step5').style.color = "red";
      if (document.forms[0].sequence_source[0].checked) {
        document.getElementById('uploaded_database').style.display = "inline";
        document.getElementById('supported_database').style.display = "None";
      }
      else if (document.forms[0].sequence_source[1].checked) {
        document.getElementById('uploaded_database').style.display = "None";
        document.getElementById('supported_database').style.display = "inline";
      }
      else {
        document.getElementById('uploaded_database').style.display = "inline";
        document.getElementById('supported_database').style.display = "None";
      }
      break;
    case 5:
      document.getElementById('submit').style.display = "inline";
      document.getElementById('step1').style.display = "list-item";
      document.getElementById('step2').style.display = "list-item";
      document.getElementById('step3').style.display = "list-item";
      document.getElementById('step4').style.display = "list-item";
      document.getElementById('step5').style.display = "list-item";
      document.getElementById('progress_step1').style.color = "black";
      document.getElementById('progress_line1').style.background = "#02656A";
      document.getElementById('progress_step2').style.color = "black";
      document.getElementById('progress_line2').style.background = "#02656A";
      document.getElementById('progress_step3').style.color = "black";
      document.getElementById('progress_line3').style.background = "#02656A";
      document.getElementById('progress_step4').style.color = "black";
      document.getElementById('progress_line4').style.background = "#02656A";
      document.getElementById('progress_step5').style.color = "black";
      if (document.forms[0].sequence_source[0].checked) {
        document.getElementById('uploaded_database').style.display = "inline";
        document.getElementById('supported_database').style.display = "None";
      }
      else if (document.forms[0].sequence_source[1].checked) {
        document.getElementById('uploaded_database').style.display = "None";
        document.getElementById('supported_database').style.display = "inline";
      }
      else {
        document.getElementById('uploaded_database').style.display = "inline";
        document.getElementById('supported_database').style.display = "None";
      }
      break;
  }
}

function OnLoad() {
  setStage(getStage());
  ChooseSearchMethod();
  ChangeMotifFile();
  ChooseSequenceSource();
}

function ChangeEmail() {

  if (!document.forms[0].address.value) {
    setStage(4);
  }
  else {
    setStage(5);
  }

  return true;
}

function ChooseSearchMethod() {

  // List of search methods
  var searchActions = [ 'cgi-bin/fimo.cgi', 'cgi-bin/mast.cgi', 'cgi-bin/glam2scan.cgi'];
  var submit_button = document.getElementById('action');

  // Only display content relevent to the selected search type 
  for (i = 0; i < document.forms[0].search_methods.length; i++) {
    var search_method = document.forms[0].search_methods[i];
    var search_parameters_div = document.getElementById(search_method.value + '_parameters');
    var motif_text_div = document.getElementById(search_method.value + '_motif');
    var motif_sample_div = document.getElementById(search_method.value + '_motif_sample');
    if (search_method.checked) {
      search_parameters_div.style.display = "";
      motif_text_div.style.display = "";
      motif_sample_div.style.display = "";
      document.forms[0].action = searchActions[i];
      submit_button.value = searchActions[i];
      if (getStage() < 3) {
        setStage(2);
      }
    }
    else {
     search_parameters_div.style.display = "None";
     motif_text_div.style.display = "None";
     motif_sample_div.style.display = "None";
    }
  }
}

function ChangeMotifFile() {
  if (document.forms[0].motifs.value) {
    if (getStage() < 4) {
      setStage(3);
    }
  }
}

function ChooseSequenceSource(ctrl) {
  if (ctrl) {
    if (ctrl.value == "supported_database") {
      update_supported_db_list('database');
      document.getElementById('supported_database').style.display = "inline";
      document.getElementById('uploaded_database').style.display = "None";
      document.getElementById('upload_db').value = "";
    }
    else {
      document.getElementById('supported_database').style.display = "None";
      document.getElementById('uploaded_database').style.display = "inline";
      document.getElementById('database').value = "";
    }
  }
}

function ChangeSequenceDatabase() {
  if (isSequenceDatabaseSet() && getStage() < 5) {
    setStage(4);
  }
}

function ResetForm() {
  setStage(1);
}
