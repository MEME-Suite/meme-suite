function change_display(id) {
  var element=document.getElementById(id);
  element.style.display=(element.style.display=='none') ? element.style.display='inline' : element.style.display='none';
}

(function () {
  var parts = window.location.search.substr(1).split("&");
  var $_GET = {};
  for (var i = 0; i < parts.length; i++) {
      var temp = parts[i].split("=");
      $_GET[decodeURIComponent(temp[0])] = decodeURIComponent(temp[1]);
  }
  var man_type = $_GET['man_type'];
  //alert(man_type);
  if (man_type == 'cmd') {man_cmd.style.display='inline'; man_web.style.display='none'}
  if (man_type == 'web') {man_web.style.display='inline'; man_cmd.style.display='none'}
})();
