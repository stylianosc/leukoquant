// [leukoquant] Shared, read-mostly volumes of the tree copies (header-only).
//
// A split/merge trial copies the whole tree; most of what it copies is never changed afterwards: the data image,
// the mask, the priors of each node and the two index maps L2S/S2L. Copying them costs about a gigabyte of
// memory traffic per trial. Instead the copy now points at the same block and the block is freed when the last
// tree holding it is deleted (a count kept here; a block that is not in the table has exactly one holder).
//
// Rules:
//   - every free of such a block goes through FreeNifti / FreeArray, which only free at the last holder;
//   - code that changes the content of a block in place must first call MakePrivateNifti, which gives the tree
//     its own copy when the block is shared (copy on write);
//   - single-threaded use only (the trees are handled by the main thread).
#ifndef _BAMOS_SHARED_H
#define _BAMOS_SHARED_H

#include <cstdlib>
#include <cstring>
#include <map>
#include "nifti1_io.h"

namespace bamos_share {

inline std::map<const void *, int> & Table() {
    static std::map<const void *, int> T;
    return T;
}

// One more holder of Block (NULL is ignored). Returns Block for convenience.
template <class T> inline T * Acquire(T * Block) {
    if (Block != NULL) {
        std::map<const void *, int>::iterator it = Table().find(Block);
        if (it == Table().end()) Table()[Block] = 2;
        else ++it->second;
    }
    return Block;
}

// One holder less. True if that was the last holder: the caller then frees the block.
inline bool Release(const void * Block) {
    std::map<const void *, int>::iterator it = Table().find(Block);
    if (it == Table().end()) return true;
    if (--it->second <= 1) Table().erase(it);  // one holder left: back to "not in the table"
    return false;
}

inline bool IsShared(const void * Block) { return Table().find(Block) != Table().end(); }

inline void FreeNifti(nifti_image * Image) {
    if (Image != NULL && Release(Image)) nifti_image_free(Image);
}

template <class T> inline void FreeArray(T * Block) {
    if (Block != NULL && Release(Block)) delete [] Block;
}

// Copy on write: if Image is shared, the caller gets a private copy (header and data) and gives up its share.
inline void MakePrivateNifti(nifti_image *& Image) {
    if (Image == NULL || !IsShared(Image)) return;
    nifti_image * Own = nifti_copy_nim_info(Image);
    if (Image->data != NULL) {
        const size_t Bytes = (size_t)Image->nvox * (size_t)Image->nbyper;
        Own->data = malloc(Bytes);
        memcpy(Own->data, Image->data, Bytes);
    }
    Release(Image);  // not the last holder: it was shared
    Image = Own;
}

// Copy on write for an array of Count elements.
template <class T> inline void MakePrivateArray(T *& Block, size_t Count) {
    if (Block == NULL || !IsShared(Block)) return;
    T * Own = new T[Count];
    memcpy(Own, Block, Count * sizeof(T));
    Release(Block);
    Block = Own;
}

}  // namespace bamos_share
#endif
