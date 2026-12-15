#pragma once
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <new>
#include <vector>
class MemoryPool
{
public:

	MemoryPool() = default;
	MemoryPool(const MemoryPool&) = delete;
	MemoryPool& operator=(const MemoryPool&) = delete;

	static constexpr size_t ChunkSize = 4096;

	void* Allocate(size_t size)
	{
		if (size > ChunkSize)
			throw std::bad_alloc();
		if (mChunks.empty() || mCurrentPos + size > ChunkSize)
		{
			uint8_t* newChunk = (uint8_t*)std::malloc(ChunkSize);
			if (!newChunk)
				throw std::bad_alloc();
			mChunks.push_back(newChunk);
			mCurrentPos = 0;
		}
		void* allocatedMemory = mChunks.back() + mCurrentPos;
		mCurrentPos += size;
		return allocatedMemory;
	}

	~MemoryPool()
	{
		for (uint8_t* pChunk : mChunks)
		{
			std::free(pChunk);
		}
	}

	static MemoryPool& GetInstance()
	{
		static MemoryPool instance;
		return instance;
	}
private:
	std::vector<uint8_t*> mChunks;
	size_t mCurrentPos = 0;
};