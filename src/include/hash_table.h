// hash_table.h 
//
//
// HASH TABLE object definitions
//
#ifndef HASH_H
#define HASH_H
#include "macros.h"

// Data structures

/* hash table entry */
typedef struct hash_table_entry HASH_TABLE_ENTRY; 
struct hash_table_entry {
  char *key1;			/* character key */ 
  int key2;			/* integer key */
  int hash_value;		// hash value of <keq1, key2>
  HASH_TABLE_ENTRY *next;	/* link to collision list */
  HASH_TABLE_ENTRY *prev;	/* backward link in collision list */
};

/* hash table */
typedef struct hash_table *HASH_TABLE;
struct hash_table {
  int n;			/* number of bins in hash table */
  HASH_TABLE_ENTRY **table;	/* array of entry pointers */
};

// Functions

int hash_keys(
  char *key1, 			/* character key */
  int key2,			/* integer key */
  int n				/* modulo */
);

HASH_TABLE hash_create(
  int n
);

void hash_destroy(
  HASH_TABLE ht			/* hash table to destroy */
);

void hash_entry_destroy(
  HASH_TABLE_ENTRY *hte         /* hash table entry to destroy */
);

BOOLEAN hash_insert(
  char *key1,    	/* character key */
  int key2,		/* integer key */
  HASH_TABLE ht         /* the hash table */
);

BOOLEAN hash_remove(
  char *key1,                   /* character key */
  int key2,                     /* integer key */
  HASH_TABLE ht                 /* the hash table */
);


HASH_TABLE_ENTRY *hash_lookup(
  char *key1,		/* character key */
  int key2, 		/* integer key */
  HASH_TABLE ht,         /* the hash table */
  int *hash_value	// hash value of keys
);

#endif 
