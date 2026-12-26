#ifndef SZ3_HUFFMAN_ENCODER_HPP
#define SZ3_HUFFMAN_ENCODER_HPP

#include <cstdint>

#include "SZ3/def.hpp"
#include "SZ3/encoder/Encoder.hpp"
#include "SZ3/utils/ByteUtil.hpp"
#include "SZ3/utils/MemoryUtil.hpp"
#include "SZ3/utils/Timer.hpp"
#if INTPTR_MAX == INT64_MAX  // 64bit system
#include "SZ3/utils/ska_hash/unordered_map.hpp"
#endif  // INTPTR_MAX == INT64_MAX
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <map>
#include <set>
#include <unordered_map>
#include <unordered_set>

namespace SZ3 {

template <class T>
class HuffmanEncoder : public concepts::EncoderInterface<T> {
   public:
    typedef struct node_t {
        struct node_t *left, *right;
        size_t freq;
        char t;  // in_node:0; otherwise:1
        T c;
    } *node;

    typedef struct HuffmanTree {
        unsigned int stateNum;
        unsigned int allNodes;
        struct node_t *pool;
        node *qqq, *qq;  // the root node of the HuffmanTree is qq[1]
        int n_nodes;     // n_nodes is for compression
        int qend;
        uint64_t **code;
        unsigned char *cout;
        int n_inode;  // n_inode is for decompression
        int maxBitCount;
    } HuffmanTree;

    HuffmanEncoder() {
        int x = 1;
        char *y = reinterpret_cast<char *>(&x);
        if (*y == 1)
            sysEndianType = 0;
        else  //=0
            sysEndianType = 1;
    }

    ~HuffmanEncoder() override { SZ_FreeHuffman(); }

    // build huffman tree
    HuffmanTree *createHuffmanTree(int stateNum) {
        HuffmanTree *huffmanTree = static_cast<HuffmanTree *>(malloc(sizeof(HuffmanTree)));
        memset(huffmanTree, 0, sizeof(HuffmanTree));
        huffmanTree->stateNum = stateNum;
        huffmanTree->allNodes = 2 * stateNum;

        huffmanTree->pool = static_cast<struct node_t *>(malloc(huffmanTree->allNodes * 2 * sizeof(struct node_t)));
        huffmanTree->qqq = static_cast<node *>(malloc(huffmanTree->allNodes * 2 * sizeof(node)));
        huffmanTree->code = static_cast<uint64_t **>(malloc(huffmanTree->stateNum * sizeof(uint64_t *)));
        huffmanTree->cout = static_cast<unsigned char *>(malloc(huffmanTree->stateNum * sizeof(unsigned char)));

        memset(huffmanTree->pool, 0, huffmanTree->allNodes * 2 * sizeof(struct node_t));
        memset(huffmanTree->qqq, 0, huffmanTree->allNodes * 2 * sizeof(node));
        memset(huffmanTree->code, 0, huffmanTree->stateNum * sizeof(uint64_t *));
        memset(huffmanTree->cout, 0, huffmanTree->stateNum * sizeof(unsigned char));
        huffmanTree->qq = huffmanTree->qqq - 1;
        huffmanTree->n_nodes = 0;
        huffmanTree->n_inode = 0;
        huffmanTree->qend = 1;

        return huffmanTree;
    }

    /**
     * build huffman tree using bins
     * @param bins
     * @param stateNum
     */
    void preprocess_encode(const std::vector<T> &bins, int stateNum) override {
        preprocess_encode(bins.data(), bins.size(), stateNum);
    }

    /**
     * build huffman tree using bins
     * @param bins
     * @param num_bin
     * @param stateNum
     */
    void preprocess_encode(const T *bins, size_t num_bin, int stateNum) {
        nodeCount = 0;
        if (num_bin == 0) {
            throw std::invalid_argument("Huffman bins should not be empty");
        }
        init(bins, num_bin);
        for (unsigned int i = 0; i < huffmanTree->stateNum; i++)
            if (huffmanTree->code[i]) nodeCount++;
        nodeCount = nodeCount * 2 - 1;
    }

    // save the huffman Tree in the compressed data
    void save(uchar *&c) override {
        // auto cc = c;
        write(offset, c);
        int32ToBytes_bigEndian(c, nodeCount);
        c += sizeof(int);
        int32ToBytes_bigEndian(c, huffmanTree->stateNum / 2);
        c += sizeof(int);
        uint totalSize = 0;  // = convert_HuffTree_to_bytes_anyStates(nodeCount, c);
        // std::cout << "nodeCount = " << nodeCount << std::endl;
        if (nodeCount <= 256)
            totalSize = convert_HuffTree_to_bytes_anyStates<unsigned char>(nodeCount, c);
        else if (nodeCount <= 65536)
            totalSize = convert_HuffTree_to_bytes_anyStates<unsigned short>(nodeCount, c);
        else
            totalSize = convert_HuffTree_to_bytes_anyStates<unsigned int>(nodeCount, c);
        c += totalSize;
        //            return c - cc;
    }

    size_t size_est() override {
        size_t b = (nodeCount <= 256) ? sizeof(unsigned char)
                                      : ((nodeCount <= 65536) ? sizeof(unsigned short) : sizeof(unsigned int));
        return 1 + 2 * nodeCount * b + nodeCount * sizeof(unsigned char) + nodeCount * sizeof(T) + sizeof(int) +
               sizeof(int) + sizeof(T);
    }

    // perform encoding
    size_t encode(const std::vector<T> &bins, uchar *&bytes) override {
        return encode(bins.data(), bins.size(), bytes);
    }

    // perform encoding
    size_t encode(const T *bins, size_t num_bin, uchar *&bytes) {
        size_t outSize = 0;
        size_t i = 0;
        unsigned char bitSize = 0, byteSize, byteSizep;
        int state;
        uchar *p = bytes + sizeof(size_t);
        int lackBits = 0;
        // int64_t totalBitSize = 0, maxBitSize = 0, bitSize21 = 0, bitSize32 = 0;
        for (i = 0; i < num_bin; i++) {
            state = bins[i] - offset;
            bitSize = huffmanTree->cout[state];

            if (lackBits == 0) {
                byteSize = bitSize % 8 == 0
                               ? bitSize / 8
                               : bitSize / 8 + 1;  // it's equal to the number of bytes involved (for *outSize)
                byteSizep = bitSize / 8;           // it's used to move the pointer p for next data
                if (byteSize <= 8) {
                    int64ToBytes_bigEndian(p, (huffmanTree->code[state])[0]);
                    p += byteSizep;
                } else  // byteSize>8
                {
                    int64ToBytes_bigEndian(p, (huffmanTree->code[state])[0]);
                    p += 8;
                    int64ToBytes_bigEndian(p, (huffmanTree->code[state])[1]);
                    p += (byteSizep - 8);
                }
                outSize += byteSize;
                lackBits = bitSize % 8 == 0 ? 0 : 8 - bitSize % 8;
            } else {
                *p = (*p) | static_cast<unsigned char>((huffmanTree->code[state])[0] >> (64 - lackBits));
                if (lackBits < bitSize) {
                    p++;

                    int64_t newCode = (huffmanTree->code[state])[0] << lackBits;
                    int64ToBytes_bigEndian(p, newCode);

                    if (bitSize <= 64) {
                        bitSize -= lackBits;
                        byteSize = bitSize % 8 == 0 ? bitSize / 8 : bitSize / 8 + 1;
                        byteSizep = bitSize / 8;
                        p += byteSizep;
                        outSize += byteSize;
                        lackBits = bitSize % 8 == 0 ? 0 : 8 - bitSize % 8;
                    } else  // bitSize > 64
                    {
                        byteSizep = 7;  // must be 7 bytes, because lackBits!=0
                        p += byteSizep;
                        outSize += byteSize;

                        bitSize -= 64;
                        if (lackBits < bitSize) {
                            *p = (*p) | static_cast<unsigned char>((huffmanTree->code[state])[0] >> (64 - lackBits));
                            p++;
                            newCode = (huffmanTree->code[state])[1] << lackBits;
                            int64ToBytes_bigEndian(p, newCode);
                            bitSize -= lackBits;
                            byteSize = bitSize % 8 == 0 ? bitSize / 8 : bitSize / 8 + 1;
                            byteSizep = bitSize / 8;
                            p += byteSizep;
                            outSize += byteSize;
                            lackBits = bitSize % 8 == 0 ? 0 : 8 - bitSize % 8;
                        } else  // lackBits >= bitSize
                        {
                            *p = (*p) | static_cast<unsigned char>((huffmanTree->code[state])[0] >> (64 - bitSize));
                            lackBits -= bitSize;
                        }
                    }
                } else  // lackBits >= bitSize
                {
                    lackBits -= bitSize;
                    if (lackBits == 0) p++;
                }
            }
        }
        write(outSize, bytes);
        bytes += outSize;  // move pointer to end of encoded array
        return outSize;
    }

    void postprocess_encode() override { SZ_FreeHuffman(); }

    void preprocess_decode() override {}

    // perform decoding
    std::vector<T> decode(const uchar *&bytes, size_t targetLength) override {
        node t = treeRoot;
        std::vector<T> out(targetLength);
        size_t i = 0, byteIndex = 0, count = 0;
        int r;
        node n = treeRoot;
        /// Bytes available for the encoded payload, recorded by load(). Used to bound all reads below.
        size_t remaining = decode_remaining_length;
        if (remaining < sizeof(size_t))
            throw std::out_of_range("SZ3 Huffman: truncated encoded length");
        size_t encodedLength = 0;
        read(encodedLength, bytes);
        remaining -= sizeof(size_t);
        if (n->t)  // root->t==1 means that all state values are the same (constant)
        {
            for (count = 0; count < targetLength; count++)
                out[count] = static_cast<T>(static_cast<int64_t>(n->c) + offset);
            return out;
        }

        if (encodedLength > remaining)
            throw std::out_of_range("SZ3 Huffman: encoded length exceeds compressed buffer");

        for (i = 0; count < targetLength; i++) {
            byteIndex = i >> 3;  // i/8
            if (byteIndex >= encodedLength)
                throw std::out_of_range("SZ3 Huffman: corrupted encoded stream");
            r = i % 8;
            if (((bytes[byteIndex] >> (7 - r)) & 0x01) == 0)
                n = n->left;
            else
                n = n->right;

            if (n == nullptr)
                throw std::out_of_range("SZ3 Huffman: corrupted tree");

            if (n->t) {
                out[count] = static_cast<T>(static_cast<int64_t>(n->c) + offset);
                n = t;
                count++;
            }
        }
        bytes += encodedLength;
        return out;
    }

    void postprocess_decode() override {
        SZ_FreeHuffman();
        decode_nodes = std::vector<node_t>();
    }

    // load Huffman tree
    void load(const uchar *&c, size_t &remaining_length) override {
        read(offset, c, remaining_length);
        if (remaining_length < 2 * sizeof(int))
            throw std::out_of_range("SZ3 Huffman: truncated tree header");
        nodeCount = bytesToInt32_bigEndian(c);
        /// `nodeCount` comes from untrusted data. Bound it before it is used in size computations so
        /// the tree_bytes arithmetic below cannot overflow and the tree cannot be read past the buffer.
        if (nodeCount <= 0 || static_cast<size_t>(nodeCount) > remaining_length)
            throw std::out_of_range("SZ3 Huffman: invalid node count");
        const size_t index_size = (nodeCount <= 256)
                                      ? sizeof(unsigned char)
                                      : ((nodeCount <= 65536) ? sizeof(unsigned short) : sizeof(unsigned int));
        /// The state count is stored after the node count. Only the encoder needs it, so it is skipped.
        const size_t tree_bytes =
            2 * sizeof(int) + 1 + static_cast<size_t>(nodeCount) * (2 * index_size + sizeof(T) + sizeof(unsigned char));
        if (tree_bytes > remaining_length)
            throw std::out_of_range("SZ3 Huffman: tree exceeds compressed buffer");

        const uchar *tree = c + 2 * sizeof(int);
        if (nodeCount <= 256)
            read_tree<unsigned char>(tree);
        else if (nodeCount <= 65536)
            read_tree<unsigned short>(tree);
        else
            read_tree<unsigned int>(tree);
        treeRoot = decode_nodes.data();
        c += tree_bytes;
        remaining_length -= tree_bytes;
        decode_remaining_length = remaining_length;
        loaded = true;
    }

    bool isLoaded() const { return loaded; }

   private:
    HuffmanTree *huffmanTree = nullptr;
    node treeRoot;
    unsigned int nodeCount = 0;
    uchar sysEndianType;  // 0: little endian, 1: big endian
    bool loaded = false;
    size_t decode_remaining_length = 0;
    T offset;

    std::vector<node_t> decode_nodes;  // the nodes of a loaded tree, in the stored order

    // Reads the tree written by convert_HuffTree_to_bytes_anyStates: node i of the stored tree is decode_nodes[i].
    template <class T1>
    void read_tree(const uchar *bytes) {
        const size_t n = nodeCount;
        const uchar *L = bytes + 1;
        const uchar *R = L + n * sizeof(T1);
        const uchar *C = R + n * sizeof(T1);
        const uchar *t = C + n * sizeof(T);
        decode_nodes.assign(n, node_t{});
        for (size_t i = 0; i < n; i++) {
            node_t &x = decode_nodes[i];
            memcpy(&x.c, C + i * sizeof(T), sizeof(T));
            x.t = t[i];
            if (x.t) continue;
            T1 l, r;
            memcpy(&l, L + i * sizeof(T1), sizeof(T1));
            memcpy(&r, R + i * sizeof(T1), sizeof(T1));
            // pad_tree gives a child a higher index than its parent, so every walk ends at a leaf.
            if (l <= i || l >= n || r <= i || r >= n)
                throw std::out_of_range("SZ3 Huffman: invalid child index in tree");
            x.left = &decode_nodes[l];
            x.right = &decode_nodes[r];
        }
    }

    node new_node(size_t freq, T c, node a, node b) {
        node n = huffmanTree->pool + huffmanTree->n_nodes++;
        if (freq) {
            n->c = c;
            n->freq = freq;
            n->t = 1;
            // printf("new_node: c = %d, freq = %zu, t = %d \n", n->c, n->freq, n->t);
        } else {
            n->left = a;
            n->right = b;
            n->freq = a->freq + b->freq;
            n->t = 0;
            // printf("new_node: c = %d, freq = %zu, t = %d, left = %d, right = %d \n", n->c, n->freq, n->t, n->left->c,
            // n->right->c);
            // n->c = 0;
        }
        return n;
    }

    /* priority queue */
    void qinsert(node n) {
        int j, i = huffmanTree->qend++;
        while ((j = (i >> 1)))  // j=i/2
        {
            if (huffmanTree->qq[j]->freq <= n->freq) break;
            huffmanTree->qq[i] = huffmanTree->qq[j], i = j;
        }
        huffmanTree->qq[i] = n;
    }

    node qremove() {
        int i = 1, l;
        node n = huffmanTree->qq[i = 1];
        node p;
        if (huffmanTree->qend < 2) return nullptr;
        huffmanTree->qend--;
        huffmanTree->qq[i] = huffmanTree->qq[huffmanTree->qend];

        while ((l = (i << 1)) < huffmanTree->qend) {  // l=(i*2)
            if (l + 1 < huffmanTree->qend && huffmanTree->qq[l + 1]->freq < huffmanTree->qq[l]->freq) l++;
            if (huffmanTree->qq[i]->freq > huffmanTree->qq[l]->freq) {
                p = huffmanTree->qq[i];
                huffmanTree->qq[i] = huffmanTree->qq[l];
                huffmanTree->qq[l] = p;
                i = l;
            } else {
                break;
            }
        }
        return n;
    }

    /* walk the tree and put 0s and 1s */
    /**
     * @out1 should be set to 0.
     * @out2 should be 0 as well.
     * @index: the index of the byte
     * */
    void build_code(node n, int len, uint64_t out1, uint64_t out2) {
        if (n->t) {
            huffmanTree->code[n->c] = static_cast<uint64_t *>(malloc(2 * sizeof(uint64_t)));
            if (len <= 64) {
                /// A Huffman tree with a single symbol (constant data) gives a zero-length code; shifting a
                /// 64-bit value by 64 is undefined behavior, so handle len == 0 explicitly.
                (huffmanTree->code[n->c])[0] = (len == 0) ? 0 : (out1 << (64 - len));
                (huffmanTree->code[n->c])[1] = out2;
            } else {
                (huffmanTree->code[n->c])[0] = out1;
                (huffmanTree->code[n->c])[1] = (len >= 128) ? out2 : (out2 << (128 - len));
            }
            huffmanTree->cout[n->c] = static_cast<unsigned char>(len);
            // std::cout << "build_code: c = " << n->c << ", len = " << len << ", out1 = " << out1 << ", out2 = " << out2
            //           << ", code0 = " << (huffmanTree->code[n->c])[0] << ", code1 = " << (huffmanTree->code[n->c])[1]
            //           << std::endl;
            return;
        }
        int index = len >> 6;  //=len/64
        if (index == 0) {
            out1 = out1 << 1;
            out1 = out1 | 0;
            build_code(n->left, len + 1, out1, 0);
            out1 = out1 | 1;
            build_code(n->right, len + 1, out1, 0);
        } else {
            if (len % 64 != 0) out2 = out2 << 1;
            out2 = out2 | 0;
            build_code(n->left, len + 1, out1, out2);
            out2 = out2 | 1;
            build_code(n->right, len + 1, out1, out2);
        }
    }

    /**
     * Compute the frequency of the data and build the Huffman tree
     * @param HuffmanTree* huffmanTree (output)
     * @param int *s (input)
     * @param size_t length (input)
     * */
    void init(const T *s, size_t length) {
        T max = s[0];
        offset = s[0];  // offset is min

#if (SZ3_USE_SKA_HASH) && (INTPTR_MAX == INT64_MAX)  // use ska for 64bit system
        ska::unordered_map<T, size_t> frequency;
#else   // most likely 32bit system
        std::unordered_map<T, size_t> frequency;
#endif  // INTPTR_MAX == INT64_MAX

        for (size_t i = 0; i < length; i++) {
            frequency[s[i]] += 1;
        }

        for (const auto &kv : frequency) {
            auto k = kv.first;
            if (k > max) {
                max = k;
            }
            if (k < offset) {
                offset = k;
            }
        }

        int stateNum = max - offset + 2;
        huffmanTree = createHuffmanTree(stateNum);

        // to produce the same huffman three on linux & win, we need to iterate through ordered_map in a fixed order
        std::vector<size_t> frequencyList(stateNum, 0);
        for (const auto &kv : frequency) {
            frequencyList[kv.first - offset] = kv.second;
        }
        for (int i = 0; i < stateNum; i++) {
            if (frequencyList[i] != 0) {
                qinsert(new_node(frequencyList[i], i, nullptr, nullptr));
            }
        }
        // for (const auto &f : frequency) {
        //     qinsert(new_node(f.second, f.first - offset, nullptr, nullptr));
        // }

        while (huffmanTree->qend > 2) {
            auto left = qremove();
            auto right = qremove();
            qinsert(new_node(0, 0, left, right));
        }

        build_code(huffmanTree->qq[1], 0, 0, 0);
        treeRoot = huffmanTree->qq[1];
    }

    template <class T1>
    void pad_tree(T1 *L, T1 *R, T *C, unsigned char *t, unsigned int i, node root) {
        C[i] = root->c;
        t[i] = root->t;
        node lroot = root->left;
        if (lroot != nullptr) {
            huffmanTree->n_inode++;
            L[i] = huffmanTree->n_inode;
            pad_tree(L, R, C, t, huffmanTree->n_inode, lroot);
        }
        node rroot = root->right;
        if (rroot != nullptr) {
            huffmanTree->n_inode++;
            R[i] = huffmanTree->n_inode;
            pad_tree(L, R, C, t, huffmanTree->n_inode, rroot);
        }
    }

    template <class T1>
    unsigned int convert_HuffTree_to_bytes_anyStates(unsigned int nodeCount, unsigned char *out) {
        T1 *L = static_cast<T1 *>(malloc(nodeCount * sizeof(T1)));
        memset(L, 0, nodeCount * sizeof(T1));
        T1 *R = static_cast<T1 *>(malloc(nodeCount * sizeof(T1)));
        memset(R, 0, nodeCount * sizeof(T1));
        T *C = static_cast<T *>(malloc(nodeCount * sizeof(T)));
        memset(C, 0, nodeCount * sizeof(T));
        unsigned char *t = static_cast<unsigned char *>(malloc(nodeCount * sizeof(unsigned char)));
        memset(t, 0, nodeCount * sizeof(unsigned char));

        pad_tree(L, R, C, t, 0, huffmanTree->qq[1]);

        unsigned int totalSize =
            1 + 2 * nodeCount * sizeof(T1) + nodeCount * sizeof(unsigned char) + nodeCount * sizeof(T);
        //*out = (unsigned char*)malloc(totalSize);
        out[0] = sysEndianType;
        memcpy(out + 1, L, nodeCount * sizeof(T1));
        memcpy(out + 1 + nodeCount * sizeof(T1), R, nodeCount * sizeof(T1));
        memcpy(out + 1 + 2 * nodeCount * sizeof(T1), C, nodeCount * sizeof(T));
        memcpy(out + 1 + 2 * nodeCount * sizeof(T1) + nodeCount * sizeof(T), t, nodeCount * sizeof(unsigned char));

        free(L);
        free(R);
        free(C);
        free(t);
        return totalSize;
    }

    void SZ_FreeHuffman() {
        if (huffmanTree != nullptr) {
            size_t i;
            free(huffmanTree->pool);
            huffmanTree->pool = nullptr;
            free(huffmanTree->qqq);
            huffmanTree->qqq = nullptr;
            for (i = 0; i < huffmanTree->stateNum; i++) {
                if (huffmanTree->code[i] != nullptr) free(huffmanTree->code[i]);
            }
            free(huffmanTree->code);
            huffmanTree->code = nullptr;
            free(huffmanTree->cout);
            huffmanTree->cout = nullptr;
            free(huffmanTree);
            huffmanTree = nullptr;
        }
    }
};
}  // namespace SZ3

#endif
